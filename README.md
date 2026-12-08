# Contact Atlas — 1EMA / 1M17 / 1BRS

A single-file, fully offline protein-structure viewer built for the JLU‑CP 2027 Dry Lab, Task 2.
Open `index.html` and inspect three structures, their binding sites and every residue within
5.0 Å of a highlighted target — with labels that never overlap and never cover the ligand.

![1EMA overview](screenshots/01-1ema-overview.png)

## Open it

* Double-click `index.html` (Windows / macOS / Linux desktop).
* No server, no install, no build step, no network access. Everything — 3Dmol.js, CSS, app code
  and the three PDB files — is inlined in that one file.
* Tested in Microsoft Edge 158 (Chromium) headless; the page uses standard DOM + WebGL only.
  A current version of Chrome, Edge, Firefox or Safari with WebGL enabled is required; if
  WebGL is unavailable the page shows a readable fallback instead of a blank canvas.

## What is inside

| Structure | What it is | Kept | Removed | Highlight target |
|---|---|---|---|---|
| **1EMA** | Green fluorescent protein, *Aequorea victoria* | chain A | water, other hetero groups | chromophore `CRO` (a covalent HETATM residue) |
| **1M17** | EGFR kinase domain + erlotinib | chain A | water, other hetero groups | ligand `AQ4` (erlotinib) |
| **1BRS** | Barnase–barstar complex | chains A and D | water, other hetero groups | the opposite chain (two-sided interface) |

Contact counts: **1EMA 26**, **1M17 20**, **1BRS 22 (A side) + 19 (D side) = 41**.

## Preprocessing

Everything is produced by `prep/prepare.py` from the untouched files in `prep/raw/`
(downloaded from RCSB PDB). The script writes cleaned PDB text to `prep/out/` and the
embeddable payload to `prep/data.json`; `prep/build.py` then inlines that payload and
`vendor/3Dmol-min.js` into `prep/app.template.html` to produce `index.html`.

What the cleaning does:

* **Chains.** Only the chains listed above are kept. 1BRS keeps A (barnase) and D (barstar);
  the other four copies in the asymmetric unit (B, C, E, F) are dropped.
* **Waters.** Every `HOH` is removed (513 atoms in 1BRS alone).
* **Other hetero groups.** All `HETATM` records are removed except the highlight target
  (`CRO` in 1EMA, `AQ4` in 1M17; 1BRS has no ligand).
* **1EMA selenomethionines.** 1EMA records four selenomethionines as `HETATM MSE`
  (residues 78, 88, 153, 218). They are *polymer* residues, not ligands, so deleting them
  would punch four holes in the β-barrel. They are normalised to `MET` (atom `SE` → `SD`,
  element `S`) and emitted as `ATOM`. This is the one deliberate reading of “delete all
  HETATM except the target”: no `HETATM` other than `CRO` remains in the output, and the
  chain stays continuous. Nothing else is renamed or rebuilt.
* **altLoc.** Only atoms with blank or `A` altLoc are kept, and the kept altLoc is blanked
  (`1M17` and `1BRS` contain a few `B` atoms). No duplicate conformers remain.
* **Insertion codes.** `iCode` is preserved and is part of the residue key.
* **Hydrogens.** Dropped if present (these three entries contain none).
* **Record types.** The embedded text contains only `ATOM`, `HETATM`, `TER` and `END`;
  the original headers, `CONECT`, `MASTER` and remarks are not shipped.
* **No runtime download.** The cleaned PDB text is a JavaScript string in `index.html`;
  3Dmol parses it at runtime. No call path in the app performs `fetch` or `XMLHttpRequest`,
  and the Network panel shows no requests while the page runs. The bundled 3Dmol build does
  contain its unused RCSB download helper (a few `fetch` / `XMLHttpRequest` strings and
  protocol-relative `models.rcsb.org` URLs); that helper is never invoked by this page.

### Contact definition (implemented exactly as specified)

A residue **R** is a contact residue if and only if **at least one heavy atom of R is within
5.0 Å of at least one heavy atom of the highlight target**.

* Heavy atom = element column ≠ `H` (when the element column is empty, the atom name with
  leading digits stripped must not start with `H`).
* Residues are keyed by `(chain, resSeq, iCode)`; residues with the same number in different
  chains are never merged.
* The minimum heavy-atom distance to the target is stored per residue, rounded to two
  decimals, and shown in the click popup.
* The target residue itself is never listed as a contact.
* 1BRS is computed twice: `contacts_a` = chain A residues against chain D atoms,
  `contacts_d` = chain D residues against chain A atoms.
* Because the rule is purely geometric, covalent neighbours are included. In 1EMA, Phe64 and
  Val68 are 1.33 Å from CRO atoms — those are the peptide bonds that attach the chromophore
  to the chain, not non-covalent contacts. They are kept because the specification is
  “≤ 5.0 Å”, and the README says so instead of hiding them.

## The three questions

### 1. What is the biological meaning of the highlighted residues?

**1EMA (GFP).** The chromophore is formed autocatalytically from Thr65–Tyr66–Gly67 and is
deposited in 1EMA as one `CRO` residue numbered 66, so residues 65 and 67 do not exist as
separate residues. The 5 Å shell (26 residues) is essentially the inner wall of the β-barrel:
Thr62/Thr63 and Phe64/Val68 sit at the two covalent junctions to CRO (the 1.33 Å entries),
while Arg96, Tyr92, Gln94, Tyr145, Asn146, His148, Thr203, Ser205 and Glu222 line the
chromophore cavity. These are the residues that shape the environment of the chromophore —
the reason GFP’s spectrum and brightness are sensitive to mutations in the barrel — rather
than a drug-binding pocket. Glu222 is the conserved residue at the base of the barrel long
discussed in the chromophore protonation network; the authoritative output of this project is
the contact list, not a mechanism claim.

**1M17 (EGFR + erlotinib).** `AQ4` is erlotinib, a type-I EGFR tyrosine-kinase inhibitor that
occupies the ATP site. The 20 contact residues outline that site: Leu694, Gly695, Val702 in
the N-lobe; Ala719 and the catalytic lysine Lys721; the hinge segment Thr766–Gln767–Leu768–
Met769–Pro770–Phe771–Gly772–Cys773, with Met769 at 2.70 Å; Leu764/Ile765; Met742/Glu738;
and Leu820/Thr830 with Asp831 from the DFG motif. That is exactly the shape of the ATP cleft
that gives erlotinib its affinity and its selectivity over other kinases.

**1BRS (barnase–barstar).** Barnase is a 108-residue extracellular RNase; barstar is its
89-residue intracellular inhibitor. The interface list has 22 barnase-side and 19 barstar-side
residues (41 in total). Charged residues dominate — Lys27, Arg59, Glu60, Arg83, Arg87 and
His102 on barnase; Asp35, Asp39, Glu46 and Glu76 on barstar — together with aromatics such as
Trp35/Phe56/Phe82/Phe106 and Trp38/Trp44/Tyr29/Tyr30. The shortest heavy-atom distances
(2.50 Å for Arg83 and for Asp39) are in salt-bridge/hydrogen-bond range, consistent with the
very tight, highly complementary barnase–barstar complex.

### 2. What trade-offs did you make in colour, layout, camera and default representation?

* **Colour.** A near-black canvas (`#0C1116`) keeps the grey-blue cartoon (`#6E8CA0`) legible
  and makes the amber ligand (`#E0A458`) the warmest thing on screen. Contact residues use
  coral (`#E2725B`) for the A/ligand side and teal (`#6FB3B8`) for the D side of 1BRS: warm
  target, cool partner, and a hue pair that survives most colour-vision deficiencies. The
  palette was deliberately not 3Dmol’s default green/rainbow, which reads as “untouched
  library output”. An Okabe–Ito switch is available for stronger colour-blind separation.
* **Layout.** A 288 px control rail on the left, canvas on the right. At 1440 px the canvas is
  1152 px wide, and the rail groups exactly the three decisions a viewer makes first
  (structure, representation, display). Tools that act on the view — measure, export, help —
  sit in the top-right corner of the canvas, and the legend/contact count in the bottom-left,
  where the eye already is after looking at the structure.
* **Camera.** The camera is fitted to the ligand with `zoomTo`, then pulled back (×1/0.32 for
  1EMA, ×1/0.30 for 1M17) so the whole 5 Å shell and its labels have room, and tilted 8° to
  avoid a flat, orthographic look. 1BRS fits the union of both contact sets. Every structure
  remembers its own camera, representation and surface state.
* **Default representations.** Protein cartoon + ligand ball-and-stick + contact sticks shows
  the fold, the chemistry of the target and the contact shell at the same time. The molecular
  surface is **off** by default: it hides the very contacts the page is about and costs time
  to compute; it is one click away with an opacity slider. Labels are **on** by default because
  the task requires every contact residue to be labelled.
* **Labels.** Labels are an HTML overlay, not 3D sprites: text stays at one crisp size,
  collision avoidance is a 2D box-packing problem, and leader lines can be drawn from the
  Cα to the label without fighting the renderer.

### 3. Which step took the longest, and how was it solved?

**The label engine.** 41 labels on 1BRS and 26 on 1EMA sit in a very small screen area, and
the naive sprite approach produced overlapping labels that covered the ligand. The solution
was a small layout engine in `index.html`:

1. project each contact residue’s Cα to screen space with `viewer.modelToScreen`;
2. project every ligand atom and build a protected ligand box;
3. for each label, try a ring of candidate positions at increasing radius, preferring the side
   away from the ligand, and reject any box that intersects another label, the ligand box, or
   the UI chrome (title, toolbar, legend, measure bar);
4. if no candidate is free, pick the position with the smallest overlap penalty, so no residue
   is ever silently dropped;
5. draw a 1 px leader line from the Cα to the nearest edge of the label box;
6. recompute the layout inside a `requestAnimationFrame` loop whenever the camera matrix
   changes, so labels follow rotation, zoom and the 220 ms camera transition.

The iteration was driven by programmatic checks in headless Edge at 1440×900 and 1280×800:
every visible label’s bounding box was compared against every other one and against the
projected ligand box. The final build reports **0 label–label overlaps and 0 label–ligand
overlaps for all three structures at both sizes** (26/20/41 labels). The same loop is what
makes the screenshots trustworthy: they are captures of the real page, not mock-ups.

## Verification performed

Data (`python prep/prepare.py`):

* Chain/hetero audit passes: 1EMA = chain A + CRO only; 1M17 = chain A + AQ4 only;
  1BRS = chains A and D, no HETATM. Zero waters remain.
* Two random contacts per structure were recomputed independently (brute force over all
  atom pairs, not the residue-grouped path used to build the list) and matched the stored
  value to two decimals:

  | Structure | Residue | Stored (Å) | Recomputed (Å) |
  |---|---|---|---|
  | 1EMA | Tyr92 | 4.43 | 4.43 |
  | 1EMA | Val61 | 2.78 | 2.78 |
  | 1M17 | Gln767 | 3.15 | 3.15 |
  | 1M17 | Lys721 | 3.70 | 3.70 |
  | 1BRS | Lys62 (A) | 4.49 | 4.49 |
  | 1BRS | Ile55 (A) | 4.90 | 4.90 |
  | 1BRS | Gly43 (D) | 3.07 | 3.07 |
  | 1BRS | Tyr29 (D) | 2.65 | 2.65 |

Single-file / offline audit:

* `grep -nE "https?://|<script[^>]+src|<link[^>]+href|@import|url\(" index.html` → no output
  (absolute URL schemes and the source-map comment were removed; a few protocol-relative
  strings remain inside 3Dmol's unused download helper and are never requested).
* `index.html` is 1.03 MB, well below the 8 MB limit.
* The page was loaded from `file://` with the network emulated offline in headless Edge:
  the only requests were the document itself and 3Dmol’s local `blob:` surface worker;
  zero `http(s)` requests, zero console errors.
* 10 consecutive structure switches: single live model, no errors, no WebGL context loss.
  5 surface toggles: no errors; surface generation 0.5–0.6 s under software rendering.
* Export produced a valid PNG named after the structure (`contact-atlas-1m17.png`).
* 390×844: the control rail collapses into a drawer, the canvas keeps the full width and all
  toolbar buttons remain usable.

## File structure

```
index.html                  final single-file app (the deliverable)
README.md                   this file
AI_USAGE.md                 AI usage record
screenshots/                01 1EMA, 02 1M17 pocket + popup, 03 1BRS interface (real captures)
prep/
  raw/1EMA.pdb 1M17.pdb 1BRS.pdb   untouched RCSB downloads
  prepare.py                cleaning + 5 Å heavy-atom contact computation + self-checks
  out/1ema.pdb 1m17.pdb 1brs.pdb  cleaned structures actually embedded
  data.json                 embeddable payload (PDB text + contact lists)
  app.template.html         readable source of the app (HTML/CSS/JS)
  build.py                  inlines 3Dmol + data into index.html and runs the static audit
vendor/3Dmol-min.js          official 3Dmol.js 2.5.5 build, byte-identical to npm (SHA-256 checked)
vendor/3Dmol-min.js.LICENSE.txt  its BSD-3-Clause licence text
```

To rebuild after editing the template:

```
python prep/prepare.py     # re-clean PDBs and recompute contacts
python prep/build.py       # regenerate index.html and run the audit
```

The reviewer does **not** need either command: `index.html` is the finished artifact.

## Library and licence

**3Dmol.js 2.5.5** (npm `3dmol@2.5.5`, file `build/3Dmol-min.js`, 537,792 bytes,
BSD-3-Clause). The full minified build is inlined in the `<script>` block; its trailing
source-map comment was removed and absolute URLs inside unused helper functions were
neutralised so the page loads no external resource. The licence text is kept at
`vendor/3Dmol-min.js.LICENSE.txt`. No jQuery, React, Vue, Tailwind, CDN,
external font or icon library is used.

## Known limitations

* **Surface cost.** VDW surface generation takes roughly 0.5–3 s (0.5–0.8 s here with software
  WebGL). Only one surface exists at a time; changing the opacity slider removes and recomputes
  it, which can flash briefly.
* **Surface hides contacts.** With the surface on, buried contact sticks can be dimmed by the
  translucent surface; toggle it off or lower the opacity to inspect them.
* **Mobile label density.** At 390 px the label engine keeps labels non-overlapping but the
  scene is dense; labels can be switched off with `L`, and the control drawer covers part of
  the canvas while open.
* **PNG export is canvas-only.** The task allows `canvas.toDataURL()`; the HTML labels and
  leader lines are not composited into the exported PNG. 3D measurement labels (drawn by
  3Dmol) are included.
* **Cartoon break at CRO.** 1EMA’s chromophore is a HETATM residue replacing residues 65–67,
  so the cartoon has a small break at the chromophore. The chromophore itself is drawn in
  full as the amber ball-and-stick target.
* **Labels for off-screen residues.** When the user zooms in so far that a residue is outside
  the canvas, its label is not drawn (its count stays in the panel and legend); this keeps
  labels attached to geometry instead of piling up at the edges.
* **No hydrogen bonds / interactions.** Contacts are pure heavy-atom distances, as specified;
  the viewer does not classify salt bridges or hydrogen bonds.

## Data credits

Coordinates from the RCSB PDB entries **1EMA**, **1M17** and **1BRS**. Rendering by
**3Dmol.js 2.5.5** (BSD-3-Clause). No coordinates, distances or screenshots were fabricated;
all distances in the page are the output of `prep/prepare.py`.
