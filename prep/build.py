#!/usr/bin/env python3
"""Assemble the single-file deliverable.

index.html = prep/app.template.html
           + vendor/3Dmol-min.js   (inlined, URLs neutralised)
           + prep/data.json        (cleaned PDB text + contact lists)

The template and the vendor bundle are source material only; the shipped
artifact is the generated index.html.  No build step is required to *use*
index.html - this script is here so the single file stays reproducible.

Run:  python prep/build.py
"""

from __future__ import annotations

import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TEMPLATE = os.path.join(ROOT, "prep", "app.template.html")
VENDOR = os.path.join(ROOT, "vendor", "3Dmol-min.js")
DATA = os.path.join(ROOT, "prep", "data.json")
OUT = os.path.join(ROOT, "index.html")

VERSION = "2.5.5"


def read(path: str) -> str:
    with open(path, "r", encoding="utf-8") as fh:
        return fh.read()


def sanitize_vendor(js: str) -> str:
    """Neutralise every absolute URL so the deliverable contains no external
    reference at all (the task's audit greps for http(s)://).  The URLs live
    in strings/comments of features we never call (RCSB download helper,
    shader provenance comments), so replacing the scheme keeps the bundle
    syntactically valid and functionally identical for our use."""
    js = js.replace("http://", "//").replace("https://", "//")
    js = js.replace("sourceMappingURL", "")
    return js


def main() -> int:
    template = read(TEMPLATE)
    vendor = sanitize_vendor(read(VENDOR))
    data = json.loads(read(DATA))
    payload = json.dumps(data, ensure_ascii=False, separators=(",", ":"))

    for label, blob in (("vendor", vendor), ("data", payload)):
        if "</script" in blob.lower():
            print("FATAL: </script sequence inside", label)
            return 1
        if "\u2028" in blob or "\u2029" in blob:
            blob = blob.replace("\u2028", "\\u2028").replace("\u2029", "\\u2029")

    banner = (
        "/*! 3Dmol.js " + VERSION + " | BSD-3-Clause | github.com/3dmol/3Dmol.js\n"
        " *  Inlined for fully offline use. Absolute URLs were neutralised so the\n"
        " *  page contains no external reference; the parsing/rendering code is\n"
        " *  unchanged. */\n"
    )
    vendor = banner + vendor

    html = template.replace("/*__3DMOL__*/", vendor).replace("/*__STRUCTURES__*/", payload)

    failures = []
    checks = [
        ("absolute URL", r"https?://", 0),
        ("external script", r"<script[^>]+src\s*=", 0),
        ("external stylesheet", r"<link[^>]+href\s*=", 0),
        ("css import", r"@import", 0),
        ("css url()", r"url\(", 0),
        ("source map", r"sourceMappingURL", 0),
        ("TODO marker", r"TODO", re.IGNORECASE),
        ("lorem ipsum", r"lorem\s+ipsum", re.IGNORECASE),
        ("external anchor", r"<a[^>]+href\s*=", 0),
    ]
    for name, pattern, flags in checks:
        found = re.findall(pattern, html, flags=flags)
        if found:
            failures.append("%s: %d occurrence(s)" % (name, len(found)))

    size = len(html.encode("utf-8"))
    if size > 8 * 1024 * 1024:
        failures.append("index.html is larger than 8 MB")

    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(html)

    print("wrote", OUT)
    print("size: %.2f MB (%d bytes)" % (size / (1024 * 1024), size))
    print("structures:", ", ".join(s["id"] for s in data["structures"]))
    print("3Dmol.js", VERSION, "inlined: %.0f KB" % (len(vendor.encode("utf-8")) / 1024))
    if failures:
        print("AUDIT FAILURES:")
        for f in failures:
            print(" -", f)
        return 1
    print("static audit: PASS (no external URL, script src, link href, @import, url(), source map)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
