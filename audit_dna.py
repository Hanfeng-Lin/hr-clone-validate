#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Audit a SnapGene .dna file: confirm every feature and every stored primer
binding site really sits where the file says it does.

Use this on files you have just written with snapgene_writer.py. It decodes the
raw blocks itself and applies the two different coordinate conventions, so it
does NOT share code (or bugs) with the writer.

    python audit_dna.py product.dna [more.dna ...]
    python audit_dna.py --convention template.dna   # re-derive the conventions

Exit code 0 = everything placed correctly.
"""
from __future__ import print_function
import glob
import os
import struct
import sys

import xmltodict
from Bio.Seq import Seq


def rc(s):
    return str(Seq(s).reverse_complement())


def read_blocks(path):
    """Return (seq, features_xml, primers_xml)."""
    with open(path, "rb") as fh:
        if fh.read(1) != b"\t":
            raise ValueError("not a SnapGene file: %s" % path)
        n = struct.unpack(">I", fh.read(4))[0]
        fh.read(8)
        fh.read(n - 8)
        seq = feat = prim = None
        while True:
            b = fh.read(1)
            if not b:
                break
            sz = struct.unpack(">I", fh.read(4))[0]
            data = fh.read(sz)
            if ord(b) == 0:
                seq = data[1:].decode("ascii").upper()
            elif ord(b) == 5:
                prim = data.decode("utf-8")
            elif ord(b) == 10:
                feat = data.decode("utf-8")
    return seq, feat, prim


def _aslist(x):
    if x is None:
        return []
    return x if isinstance(x, list) else [x]


def audit(path, verbose=True):
    seq, feat, prim = read_blocks(path)
    issues = []
    nfeat = nprim = 0

    if feat:
        for f in _aslist(xmltodict.parse(feat)["Features"].get("Feature")):
            nfeat += 1
            for seg in _aslist(f["Segment"]):
                a, b = [int(x) for x in seg["@range"].split("-")]
                # FEATURE convention: 1-based inclusive start -> seq[a-1:b]
                if not (1 <= a <= b <= len(seq)):
                    issues.append("feature %r range %d-%d outside 1..%d"
                                  % (f["@name"], a, b, len(seq)))

    if prim:
        for p in _aslist(xmltodict.parse(prim)["Primers"].get("Primer")):
            nprim += 1
            s = p["@sequence"].upper()
            for st in _aslist(p.get("BindingSite")):
                if st.get("@simplified") == "1":
                    continue
                comps = _aslist(st["Component"])
                if len(comps) != 1 or "@hybridizedRange" not in comps[0]:
                    continue        # partial / mismatched site, not our concern
                lo, hi = [int(x) for x in st["@location"].split("-")]
                # PRIMER convention: 0-based start, inclusive end -> seq[lo:hi+1]
                sub = seq[lo:hi + 1]
                want = s if st["@boundStrand"] == "0" else rc(s)
                if sub != want:
                    off = ""
                    if seq[lo - 1:hi] == want:
                        off = ("  <-- shifted +1: the FEATURE convention "
                               "(1-based) was used for a PRIMER (0-based)")
                    issues.append("primer %r at %d-%d does not match the sequence%s"
                                  % (p["@name"], lo, hi, off))
                h1, h2 = [int(x) for x in comps[0]["@hybridizedRange"].split("-")]
                if (h1, h2) != (lo, hi):
                    issues.append("primer %r hybridizedRange %d-%d != location %d-%d"
                                  % (p["@name"], h1, h2, lo, hi))

    if verbose:
        print("%-44s %5d bp %3d feats %3d primers  %s"
              % (os.path.basename(path), len(seq), nfeat, nprim,
                 "OK" if not issues else "%d ISSUE(S)" % len(issues)))
        for m in issues:
            print("      - " + m)
    return issues


def derive_convention(paths):
    """Re-derive both conventions from genuine SnapGene files that contain primers."""
    tally = {"primer 0-based (seq[lo:hi+1])": 0, "primer 1-based (seq[lo-1:hi])": 0}
    total = 0
    for path in paths:
        seq, _, prim = read_blocks(path)
        if not prim:
            continue
        for p in _aslist(xmltodict.parse(prim)["Primers"].get("Primer")):
            for st in _aslist(p.get("BindingSite")):
                if st.get("@simplified") == "1":
                    continue
                comps = _aslist(st["Component"])
                if len(comps) != 1 or "@hybridizedRange" not in comps[0]:
                    continue
                lo, hi = [int(x) for x in st["@location"].split("-")]
                ab = st.get("@annealedBases", "").upper()
                if not ab:
                    continue
                want = ab if st["@boundStrand"] == "0" else rc(ab)
                total += 1
                if seq[lo:hi + 1] == want:
                    tally["primer 0-based (seq[lo:hi+1])"] += 1
                if seq[lo - 1:hi] == want:
                    tally["primer 1-based (seq[lo-1:hi])"] += 1
    print("perfect binding sites examined: %d" % total)
    for k, v in tally.items():
        print("   %-34s %d" % (k, v))


def main(argv):
    args = [a for a in argv[1:] if not a.startswith("--")]
    paths = []
    for a in args:
        paths.extend(glob.glob(a) or [a])
    if not paths:
        print(__doc__)
        return 2
    if "--convention" in argv:
        derive_convention(paths)
        return 0
    bad = 0
    for p in paths:
        bad += len(audit(p))
    print()
    print("AUDIT CLEAN" if bad == 0 else "%d ISSUE(S)" % bad)
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
