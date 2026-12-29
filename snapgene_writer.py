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


def mismatch_components(template, start, end, primer_seq, strand):
    """Build the Component list for a primer that does NOT match the template
    over its whole length -- a mutagenic (site-directed) primer.

    template   : the plasmid sequence the primer is annotated ON (the WILD-TYPE
                 plasmid, if you are storing mutagenesis primers on it)
    start, end : 0-based, end-exclusive footprint of the primer on `template`
    primer_seq : the primer, 5'->3' (so already revcomp'ed for a '-' primer)
    strand     : '+' or '-'

    Returns [(lo, hi_inclusive, bases), ...] in 5'->3' PRIMER order, ready to pass
    as the `components` key of a primer dict. A paired run gives (lo, hi, bases);
    an unpaired run gives (None, None, bases).

    Conventions verified against genuine SnapGene files:
      * one Component per RUN -- consecutive mismatched bases are merged into a
        single unpaired Component (`bases="GC"`, never two 1-base Components);
      * unpaired Components carry no hybridizedRange and are excluded from the
        BindingSite's annealedBases;
      * for a '-' primer the components run in primer order, i.e. DESCENDING
        template coordinates, each with revcomp'ed bases;
      * `location` still spans the whole footprint, mismatches included.
    """
    top = primer_seq if strand == "+" else _rc(primer_seq)
    if end - start != len(top):
        raise ValueError("footprint %d-%d does not match primer length %d"
                         % (start, end, len(top)))
    out, run, paired = [], None, None
    for k in range(len(top)):
        g = start + k
        hit = template[g].upper() == top[k].upper()
        if run is not None and hit == paired:
            run[1], run[2] = g, run[2] + top[k]
        else:
            if run is not None:
                out.append((run[0], run[1], run[2]) if paired else (None, None, run[2]))
            run, paired = [g, g, top[k]], hit
    if run is not None:
        out.append((run[0], run[1], run[2]) if paired else (None, None, run[2]))
    if strand == "-":
        out = [(a, b, _rc(c)) for a, b, c in out][::-1]
    return out


def _rc(s):
    return s.upper()[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def snapgene_tm(seq):
    """Tm in SnapGene's own convention, so a stored value matches what the
    Primers panel shows instead of introducing a second convention in one file.

    Nearest-neighbour, Allawi & SantaLucia 1997 table, 50 mM Na+, 250 nM primer,
    saltcorr=5. The table is not a guess: the 16 dH values sit in SnapGene.exe
    (x64 native Qt, so no decompiler needed to read them) as a 4x4 grid, rows
    GCAT, cols ACGT, stride 3 doubles -- an exact 16/16 match to Allawi97. dS is
    not stored; dG37 is, and 310.15 appears once, so dS is derived.

    ACCURACY, measured against Tm values SnapGene itself computed (primers added
    through its UI, so they carry dateAdded):
      * perfectly matched primer, 18-60 nt : MAE 0.62 C, bias -0.23 (n=29). Good.
      * primer with ONE mismatch           : MAE 3.7 C, bias +2.8 (n=73). It
        OVER-estimates, because concatenating the hybridized segments ignores
        that the duplex is broken. No simple model tried (longest segment,
        fixed or per-base penalty) got below MAE 2.6, so this is not solved --
        for a mutagenic primer treat the number as +/-4 C, or let SnapGene
        compute it by importing the primers from a list (see SKILL.md).

    Pass it the HYBRIDIZED bases (annealedBases), not the whole primer: SnapGene
    computes Tm on the duplex, so unpaired bases of a mutagenic primer are
    excluded. Needs biopython; returns None if it is unavailable.
    """
    try:
        from Bio.Seq import Seq
        from Bio.SeqUtils import MeltingTemp as mt
    except ImportError:
        return None
    return mt.Tm_NN(Seq(seq), nn_table=mt.DNA_NN3, Na=50,
                    dnac1=250, dnac2=0, saltcorr=5)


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
        bound = "0" if p["strand"] == "+" else "1"
        xml.append('<Primer recentID="%d" name="%s" sequence="%s" '
                   'description="&lt;html&gt;&lt;body&gt;%s&lt;/body&gt;&lt;/html&gt;" '
                   'dateAdded="%s">'
                   % (i, _esc(p["name"]), s, _esc(p.get("note", "")),
                      p.get("date", "2025-01-01T12:00:00Z")))
        # binding_site=False stores the primer by sequence alone, with no
        # position at all. SnapGene does NOT fill that in on open -- it rebuilds
        # a binding site only when the primer is edited and the file saved -- so
        # the primer stays unplaced until someone does that by hand, and
        # snapgene_reader / Biopython show no position either. This is a last
        # resort, not a way to avoid committing to coordinates.
        if p.get("binding_site") is False:
            xml.append('</Primer>')
            continue
        # A mutagenic primer does not match its template over its whole length.
        # Pass components=[(lo, hi_inclusive, bases), ...] in 5'->3' PRIMER order
        # (so descending template coordinates for a '-' primer). An entry with
        # lo None is an unpaired base: SnapGene writes it as a bare
        # <Component bases="X"/> with no hybridizedRange, and leaves it out of
        # annealedBases. Omit components and the primer is written as one fully
        # hybridized component. Verified against genuine SnapGene files.
        comps = p.get("components") or [(p["start"], p["end"] - 1, s)]
        annealed = "".join(cb for clo, _, cb in comps if clo is not None)
        # `location` is the HYBRIDIZED span, never the primer's full footprint.
        # An internally mismatched base still occupies a template coordinate, so
        # there the two coincide; unpaired bases at either TERMINUS are a dangling
        # tail and fall outside `location`. Deriving it from the components gets
        # both cases right. (Verified on genuine SnapGene files: location ==
        # min..max hybridizedRange for every mismatched site.)
        _h = [(clo, chi) for clo, chi, _ in comps if clo is not None]
        if not _h:
            raise ValueError("primer %r has no hybridized component" % p["name"])
        loc = "%d-%d" % (min(a for a, _ in _h), max(b for _, b in _h))
        # No tm given: compute it SnapGene's way rather than leave a number from
        # some other convention in the file. tm=None drops the attribute instead.
        _tm = p["tm"] if "tm" in p else snapgene_tm(annealed)
        _tmattr = "" if _tm is None else ' meltingTemperature="%d"' % round(_tm)
        for extra in ('', ' simplified="1"'):
            xml.append('<BindingSite%s location="%s" boundStrand="%s" annealedBases="%s"%s>'
                       % (extra, loc, bound, annealed, _tmattr))
            for clo, chi, cb in comps:
                if clo is None:
                    xml.append('<Component bases="%s"/>' % cb)
                else:
                    xml.append('<Component hybridizedRange="%d-%d" bases="%s"/>'
                               % (clo, chi, cb))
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
