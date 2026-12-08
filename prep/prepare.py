#!/usr/bin/env python3
"""Prepare the three PDB entries used by the single-file viewer.

What this script does
---------------------
1. Reads the untouched files in ``prep/raw/`` (downloaded from RCSB).
2. Cleans them according to the Task 2 data specification:
   * keep only the requested chains (1EMA/1M17: A, 1BRS: A and D),
   * drop every water molecule (HOH),
   * drop every non-polymer HETATM except the highlight target
     (CRO in 1EMA, AQ4 in 1M17; 1BRS has no ligand),
   * keep only altLoc blank or A (and blank the kept altLoc),
   * drop hydrogens (none of these entries actually contain any),
   * 1EMA's four selenomethionines are *polymer* residues recorded as
     HETATM (MSE 78/88/153/218).  Rather than deleting them and leaving
     holes in the chain, they are normalised to MET (SE -> SD, element S)
     so the cartoon remains continuous.  This is the only deviation from
     a literal "delete all HETATM" reading and it is documented in README.
3. Computes heavy-atom contacts at 5.0 A:
   residue R is a contact if any heavy atom of R is within 5.0 A of any
   heavy atom of the highlight target.  Residues are keyed by
   (chain, resSeq, iCode).  The minimum distance is stored.
4. Writes cleaned PDB text (ATOM/HETATM/TER/END only) to ``prep/out/`` and
   the embeddable structure payload to ``prep/data.json``.
5. Prints the contact counts, the full residue lists and two independent
   distance re-computations for manual checking.

Run:  python prep/prepare.py
"""

from __future__ import annotations

import json
import math
import os
import random
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW_DIR = os.path.join(ROOT, "prep", "raw")
OUT_DIR = os.path.join(ROOT, "prep", "out")
DATA_JSON = os.path.join(ROOT, "prep", "data.json")

CUTOFF = 5.0

# --------------------------------------------------------------------------
# Structure definitions (mirror of the Task 2 data table).
# --------------------------------------------------------------------------
STRUCTURES = [
    {
        "id": "1ema",
        "source": "1EMA",
        "title": "1EMA \u00b7 GFP",
        "subtitle": "Green fluorescent protein, Aequorea victoria",
        "chains": ["A"],
        "target": {
            "resn": "CRO",
            "chain": "A",
            "label": "Chromophore CRO",
            "kind": "ligand",
        },
        # 1EMA has no second chain: contacts are chain-A residues around CRO.
        "contact_groups": [
            {
                "key": "contacts",
                "label": "Contacts",
                "query_chain": "A",
                "target_selector": {"kind": "resn", "resn": "CRO", "chain": "A"},
            }
        ],
    },
    {
        "id": "1m17",
        "source": "1M17",
        "title": "1M17 \u00b7 EGFR kinase",
        "subtitle": "Epidermal growth factor receptor kinase domain with erlotinib",
        "chains": ["A"],
        "target": {
            "resn": "AQ4",
            "chain": "A",
            "label": "Erlotinib AQ4",
            "kind": "ligand",
        },
        "contact_groups": [
            {
                "key": "contacts",
                "label": "Contacts",
                "query_chain": "A",
                "target_selector": {"kind": "resn", "resn": "AQ4", "chain": "A"},
            }
        ],
    },
    {
        "id": "1brs",
        "source": "1BRS",
        "title": "1BRS \u00b7 Barnase\u2013barstar",
        "subtitle": "Barnase (chain A) in complex with barstar (chain D)",
        "chains": ["A", "D"],
        "target": {
            "resn": None,
            "chain": None,
            "label": "Partner chain",
            "kind": "chain",
        },
        # Two independent contact groups, one per side of the interface.
        "contact_groups": [
            {
                "key": "contacts_a",
                "label": "Barnase A side",
                "query_chain": "A",
                "target_selector": {"kind": "chain", "chain": "D"},
            },
            {
                "key": "contacts_d",
                "label": "Barstar D side",
                "query_chain": "D",
                "target_selector": {"kind": "chain", "chain": "A"},
            },
        ],
    },
]

# Residues recorded as HETATM that are really part of the polymer chain.
POLYMER_HETATM = {
    "MSE": {
        "new_resn": "MET",
        "atom_rename": {"SE": "SD"},
        "new_elem": "S",
    }
}


# --------------------------------------------------------------------------
# PDB parsing helpers
# --------------------------------------------------------------------------
class Atom:
    __slots__ = ("record", "serial", "name", "altloc", "resn", "chain",
                 "resseq", "icode", "x", "y", "z", "occ", "bfac", "elem",
                 "line")

    def __init__(self, line):
        self.line = line
        self.record = line[0:6].strip()
        self.serial = line[6:11]
        self.name = line[12:16]
        self.altloc = line[16]
        self.resn = line[17:20].strip()
        self.chain = line[21]
        self.resseq = line[22:26].strip()
        self.icode = line[26]
        self.x = float(line[30:38])
        self.y = float(line[38:46])
        self.z = float(line[46:54])
        self.occ = line[54:60]
        self.bfac = line[60:66]
        self.elem = line[76:78].strip()

    @property
    def key(self):
        return (self.chain, self.resseq, self.icode)

    def is_heavy(self):
        """Heavy atom per spec: element != H, or name without digits not H*."""
        if self.elem:
            return self.elem.upper() not in ("H", "D")
        name = self.name.strip().lstrip("0123456789")
        return not name.upper().startswith("H")

    def coords(self):
        return (self.x, self.y, self.z)


def read_atoms(path):
    atoms = []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(("ATOM  ", "HETATM")):
                atoms.append(Atom(line.rstrip("\n").rstrip()))
    return atoms


def residue_key(atom):
    return (atom.chain, atom.resseq, atom.icode)


def residue_label(atom):
    return atom.chain, atom.resn, atom.resseq, atom.icode


def format_atom(atom, record=None, resn=None, name=None, elem=None):
    """Rewrite a PDB atom line with a blank altLoc and (optional) edits."""
    rec = (record if record is not None else atom.record).ljust(6)[:6]
    name_field = (name if name is not None else atom.name)
    name_field = name_field.ljust(4)[:4]
    alt = " "
    rn = (resn if resn is not None else atom.resn).ljust(3)[:3]
    elem_field = (elem if elem is not None else atom.elem)
    return (
        f"{rec}{atom.serial:>5} {name_field}{alt}{rn} {atom.chain}"
        f"{atom.resseq:>4}{atom.icode}   "
        f"{atom.x:8.3f}{atom.y:8.3f}{atom.z:8.3f}"
        f"{atom.occ:>6}{atom.bfac:>6}          {elem_field:>2}"
    )


def distance(a, b):
    return math.dist(a.coords(), b.coords())


# --------------------------------------------------------------------------
# Cleaning
# --------------------------------------------------------------------------
def clean_structure(spec):
    """Return cleaned atom records plus the atoms of the highlight target."""
    path = os.path.join(RAW_DIR, spec["source"] + ".pdb")
    raw = read_atoms(path)
    kept_atoms = []
    target_atoms = []
    target_resn = (spec.get("target") or {}).get("resn")

    # Preserve chain order (A then D for 1BRS), and record TER boundaries.
    chains = spec["chains"]
    by_chain = {c: [] for c in chains}
    for atom in raw:
        if atom.chain not in by_chain:
            continue
        if atom.altloc not in (" ", "A"):
            continue
        if not atom.is_heavy():
            continue

        new = Atom(atom.line)
        new.altloc = " "
        if atom.record == "HETATM":
            if target_resn and atom.resn == target_resn and atom.chain == spec["target"]["chain"]:
                target_atoms.append(new)
                kept_atoms.append(new)
                by_chain[atom.chain].append(new)
                continue
            poly = POLYMER_HETATM.get(atom.resn)
            if poly:
                # Polymer residue recorded as HETATM: normalise, do not drop.
                new.record = "ATOM"
                new.resn = poly["new_resn"]
                for old, replacement in poly["atom_rename"].items():
                    if new.name.strip() == old:
                        new.name = new.name.replace(old, replacement)
                        # Selenium becomes sulfur only for the renamed atom.
                        new.elem = poly["new_elem"]
                kept_atoms.append(new)
                by_chain[atom.chain].append(new)
                continue
            # water and every other hetero group is dropped
            continue

        kept_atoms.append(new)
        by_chain[atom.chain].append(new)

    # Rebuild the output in file order with TER at chain boundaries.
    ordered = []
    for chain in chains:
        ordered.extend(by_chain[chain])
    if len(ordered) != len(kept_atoms):
        raise RuntimeError("chain bookkeeping mismatch for " + spec["id"])
    ordered.sort(key=lambda a: int(a.serial))

    lines = []
    current = None
    for atom in ordered:
        if current is not None and atom.chain != current:
            lines.append("TER")
        current = atom.chain
        lines.append(format_atom(atom))
    lines.append("TER")
    lines.append("END")
    pdb_text = "\n".join(lines) + "\n"

    # Re-read the embedded text so contacts are computed on exactly what is
    # shipped to the browser (guards against formatting mistakes).
    atoms = [Atom(l) for l in pdb_text.splitlines() if l.startswith(("ATOM  ", "HETATM"))]
    return pdb_text, atoms


def target_atoms_for(atoms, selector, spec):
    if selector["kind"] == "chain":
        return [a for a in atoms if a.chain == selector["chain"]]
    return [
        a for a in atoms
        if a.chain == selector["chain"] and a.resn == selector["resn"]
    ]


def compute_contacts(atoms, group, spec):
    query_chain = group["query_chain"]
    target_atoms = target_atoms_for(atoms, group["target_selector"], spec)
    if not target_atoms:
        raise RuntimeError("empty target for %s/%s" % (spec["id"], group["key"]))

    target_keys = {residue_key(a) for a in target_atoms}
    residues = {}
    for atom in atoms:
        if atom.chain != query_chain:
            continue
        if not atom.is_heavy():
            continue
        if residue_key(atom) in target_keys:
            continue
        residues.setdefault(residue_key(atom), []).append(atom)

    contacts = []
    for key, ratoms in residues.items():
        best = None
        for ra in ratoms:
            for ta in target_atoms:
                d = distance(ra, ta)
                if best is None or d < best:
                    best = d
        if best is not None and best <= CUTOFF + 1e-9:
            chain, resseq, icode = key
            contacts.append({
                "chain": chain,
                "resn": ratoms[0].resn,
                "resi": resseq,
                "icode": icode.strip(),
                "min_dist": round(best, 2),
            })
    contacts.sort(key=lambda c: (c["chain"], int(c["resi"]), c["icode"]))
    return contacts


# --------------------------------------------------------------------------
# Independent verification helpers
# --------------------------------------------------------------------------
def recompute_min_distance(atoms, contact, group):
    """Independent (brute force, no residue grouping) re-computation."""
    target = target_atoms_for(atoms, group["target_selector"], None)
    query = [
        a for a in atoms
        if a.chain == contact["chain"]
        and a.resseq == contact["resi"]
        and a.icode.strip() == contact["icode"]
        and a.is_heavy()
    ]
    best = min(distance(q, t) for q in query for t in target)
    return best


def describe(contacts):
    return ", ".join(
        "%s%s%s(%s, %.2f A)" % (c["resn"], c["resi"], c["icode"], c["chain"], c["min_dist"])
        for c in contacts
    )


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------
def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    payload = {
        "cutoff_angstrom": CUTOFF,
        "generated_by": "prep/prepare.py",
        "structures": [],
    }
    all_atoms = {}

    for spec in STRUCTURES:
        print("=" * 78)
        print("Structure", spec["id"], "(%s)" % spec["source"])
        pdb_text, atoms = clean_structure(spec)
        all_atoms[spec["id"]] = (spec, atoms)

        out_pdb = os.path.join(OUT_DIR, spec["id"] + ".pdb")
        with open(out_pdb, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(pdb_text)

        # ---- audit ----
        chains = sorted({a.chain for a in atoms})
        hetero = sorted({a.resn for a in atoms if a.record == "HETATM"})
        waters = sum(1 for a in atoms if a.resn in ("HOH", "WAT"))
        print("  chains kept :", chains, "| chain ids requested:", spec["chains"])
        print("  HETATM resns:", hetero or "(none)", "| waters:", waters)
        if chains != sorted(spec["chains"]):
            raise SystemExit("chain audit failed for " + spec["id"])
        if waters:
            raise SystemExit("water audit failed for " + spec["id"])
        if spec["target"]["kind"] == "ligand":
            allowed = {spec["target"]["resn"]}
            if set(hetero) - allowed:
                raise SystemExit("unexpected HETATM in " + spec["id"])

        entry = {
            "id": spec["id"],
            "title": spec["title"],
            "subtitle": spec["subtitle"],
            "pdb": pdb_text,
            "chains": chains,
            "target": spec["target"],
            "stats": {},
        }

        for group in spec["contact_groups"]:
            contacts = compute_contacts(atoms, group, spec)
            print("  %-12s %2d contact residues" % (group["key"], len(contacts)))
            for c in contacts:
                print("      %-3s %-4s%1s chain %s  min %.2f A" % (
                    c["resn"], c["resi"], c["icode"], c["chain"], c["min_dist"]))
            if not contacts:
                raise SystemExit("no contacts for %s/%s" % (spec["id"], group["key"]))
            entry[group["key"]] = contacts
            entry["stats"][group["key"]] = len(contacts)
            if group["key"] == "contacts":
                entry["contacts"] = contacts
                entry["stats"]["contact_count"] = len(contacts)

        # ---- independent re-computation of two contacts ----
        rng = random.Random(7)
        samples = []
        groups_by_key = {g["key"]: g for g in spec["contact_groups"]}
        for key, contact_list in ((g["key"], entry[g["key"]]) for g in spec["contact_groups"]):
            for pick in rng.sample(contact_list, min(2, len(contact_list))):
                d = recompute_min_distance(atoms, pick, groups_by_key[key])
                print("  recheck %s %s%s: stored %.2f, recomputed %.2f -> %s" % (
                    pick["chain"], pick["resn"], pick["resi"], pick["min_dist"], d,
                    "OK" if abs(d - pick["min_dist"]) <= 0.005 else "MISMATCH"))
                if abs(d - pick["min_dist"]) > 0.005:
                    raise SystemExit("distance mismatch")
                samples.append((key, pick["resn"] + pick["resi"], round(d, 2)))

        payload["structures"].append(entry)

    with open(DATA_JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=1)
    print("=" * 78)
    print("wrote", DATA_JSON, os.path.getsize(DATA_JSON), "bytes")
    for st in payload["structures"]:
        print("%s: %s" % (st["id"], st["stats"]))


if __name__ == "__main__":
    main()
