# -*- coding: utf-8 -*-
"""Write SnapGene `.dna` files (features + primers), for emitting the predicted
product of an HR assembly.

`snapgene_reader` only reads. This module writes the block layout SnapGene itself
emits, so a predicted construct can be handed back as a real `.dna` file.

Block layout
------------
    9  document properties (payload is exactly 14 bytes)
    0  sequence (1 flag byte + ASCII bases)
    8  additional sequence properties
   10  features   (XML)
    5  primers    (XML, optional)
    6  notes      (XML)

Each block is: 1-byte type, 4-byte big-endian length, payload.

!! COORDINATE CONVENTIONS DIFFER BETWEEN BLOCKS !!
--------------------------------------------------
This is the single easiest way to produce a file that looks right but is shifted
by one base. Verified empirically against 58 perfect binding sites and 70 feature
segments in genuine SnapGene files:

    Feature  Segment @range        "a-b"    ->  python seq[a-1 : b]   (1-BASED start)
    Primer   @location             "lo-hi"  ->  python seq[lo : hi+1] (0-BASED start)
    Primer   Component @hybridizedRange     ->  same as @location

Both helpers below take plain python 0-based/exclusive coordinates and do the
conversion for you. Do not hand-roll the arithmetic at the call site.
"""
import struct
import uuid
from xml.sax.saxutils import escape

__all__ = ["write_dna"]

STRAND = {"+": "1", "-": "2", ".": None, "=": "3"}


def _block(btype, payload):
    return struct.pack(">BI", btype, len(payload)) + payload


def _esc(s):
    return escape(str(s), {'"': "&quot;"})


def _features_block(features):
    """features: {start (0-based), end (exclusive), strand, type, name, color, note}"""
    xml = ['<?xml version="1.0"?><Features nextValidID="%d">' % len(features)]
    for i, f in enumerate(features):
        d = STRAND.get(f.get("strand", "."))
        ftype = f.get("type", "misc_feature")
        xml.append('<Feature recentID="%d" name="%s"%s type="%s" '
                   'allowSegmentOverlaps="0" consecutiveTranslationNumbering="1">'
                   % (i, _esc(f["name"]),
                      ' directionality="%s"' % d if d else '', _esc(ftype)))
        # FEATURE convention: 1-based inclusive start
        xml.append('<Segment range="%d-%d" color="%s" type="standard"/>'
                   % (f["start"] + 1, f["end"], f.get("color") or "#a6acb3"))
        xml.append('<Q name="label"><V text="%s"/></Q>' % _esc(f["name"]))
        if ftype == "CDS":
            xml.append('<Q name="codon_start"><V int="1"/></Q>')
            xml.append('<Q name="transl_table"><V int="1"/></Q>')
        if f.get("note"):
            xml.append('<Q name="note"><V text="%s"/></Q>' % _esc(f["note"]))
        xml.append('</Feature>')
    xml.append('</Features>')
    return "".join(xml).encode("utf-8")


def _primers_block(primers):
    """primers: {name, seq, start (0-based), end (exclusive), strand '+'/'-', tm, note}

    On an *assembled product* a cloning primer matches over its whole length — the
    5' HR tail is non-templated only against the original PCR template, not against
    the product — so each binding site is a single fully hybridized component.
    """
    xml = ['<?xml version="1.0"?><Primers nextValidID="%d">' % len(primers),
           '<HybridizationParams minContinuousMatchLen="8" allowMismatch="1" '
           'minMeltingTemperature="35" showAdditionalFivePrimeMatches="1" '
           'minimumFivePrimeAnnealing="9"/>']
    for i, p in enumerate(primers):
        s = p["seq"].upper()
        # PRIMER convention: 0-based start, inclusive end
        loc = "%d-%d" % (p["start"], p["end"] - 1)
        bound = "0" if p["strand"] == "+" else "1"
        xml.append('<Primer recentID="%d" name="%s" sequence="%s" '
                   'description="&lt;html&gt;&lt;body&gt;%s&lt;/body&gt;&lt;/html&gt;" '
                   'dateAdded="%s">'
                   % (i, _esc(p["name"]), s, _esc(p.get("note", "")),
                      p.get("date", "2025-01-01T12:00:00Z")))
        for extra in ('', ' simplified="1"'):
            xml.append('<BindingSite%s location="%s" boundStrand="%s" annealedBases="%s" '
                       'meltingTemperature="%d">'
                       % (extra, loc, bound, s, round(p.get("tm", 60))))
            xml.append('<Component hybridizedRange="%s" bases="%s"/>' % (loc, s))
            xml.append('</BindingSite>')
        xml.append('</Primer>')
    xml.append('</Primers>')
    return "".join(xml).encode("utf-8")


def write_dna(path, seq, features, topology="circular", description="",
              primers=None, methylated=True):
    """Write a SnapGene .dna file.

    seq       : the plasmid sequence (str)
    features  : list of dicts, python 0-based/exclusive coordinates
    primers   : optional list of dicts, python 0-based/exclusive coordinates
    topology  : "circular" or "linear"
    """
    seq = seq.lower()
    out = _block(9, b"SnapGene" + struct.pack(">HHH", 1, 15, 19))

    # bit0 circular, bit1 double-stranded, bit2 dam, bit3 dcm, bit4 ecoKI
    props = 0x02 | (0x1C if methylated else 0x00) | (0x01 if topology == "circular" else 0x00)
    out += _block(0, struct.pack(">b", props) + seq.encode("ascii"))

    out += _block(8, (
        "<AdditionalSequenceProperties>"
        "<UpstreamStickiness>0</UpstreamStickiness>"
        "<DownstreamStickiness>0</DownstreamStickiness>"
        "<UpstreamModification>FivePrimePhosphorylated</UpstreamModification>"
        "<DownstreamModification>FivePrimePhosphorylated</DownstreamModification>"
        "</AdditionalSequenceProperties>").encode("utf-8"))

    out += _block(10, _features_block(features))
    if primers:
        out += _block(5, _primers_block(primers))

    out += _block(6, (
        "<Notes><UUID>%s</UUID><Type>Synthetic</Type>"
        "<Description>%s</Description>"
        "<SequenceClass>UNA</SequenceClass>"
        "<TransformedInto>DH5alpha</TransformedInto></Notes>"
        % (uuid.uuid4(), _esc(description))).encode("utf-8"))

    with open(path, "wb") as fh:
        fh.write(out)
    return len(out)
