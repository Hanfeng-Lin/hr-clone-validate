---
name: hr-clone-validate
description: >
  Validate Vazyme ClonExpress / C116-style homologous-recombination (HR) cloning
  in silico from SnapGene .dna files. Use when the user wants to check whether
  PCR fragments will recombine into a plasmid, find the HR (homology) arms at each
  junction, get the assembled product size, run an around-the-horn self-HR
  mutagenesis check (point mutation / insertion / deletion), or compute primer Tm
  and annealing temperature for HR cloning. Also use it to DESIGN HR primers for
  subcloning a gene (full length or domain truncations) into tagged vectors, and
  to emit the predicted product plasmids as SnapGene .dna files with the cloning
  primers annotated.
---

# hr-clone-validate skill

Three pieces:

| file | purpose |
|---|---|
| `hr_clone_validate.py` | simulate an HR assembly from `.dna` templates + primer sequences |
| `snapgene_writer.py` | **write** the predicted product as a `.dna` file (features + primers) |
| `audit_dna.py` | re-read a written `.dna` and prove every feature/primer sits where it claims |

## When to use

Invoke this skill when the user asks to:

- check whether a set of PCR fragments will **recombine / assemble** into a
  circular plasmid (Gibson / ClonExpress / In-Fusion style);
- find the **HR arm / overlap** shared between fragments at each junction;
- predict the **assembled plasmid size** and the assembly **order/orientation**;
- validate a **self-HR mutagenesis** (around-the-horn) design — one template, one
  divergent primer pair — and classify the edit (substitution / insertion /
  deletion);
- get **whole-primer Tm** and a **recommended annealing temperature** for HR
  cloning primers;
- **design** the primers in the first place — subclone a CDS (full length, domain
  truncations, a deletion series) into one or more tagged vectors;
- hand back the **predicted product plasmids** as `.dna` files.

## Prerequisites

- Python 3.8+, `snapgene_reader`, `biopython`, `xmltodict`
  (`pip install -r requirements.txt`). Note `biopython` ≥1.80 removed
  `Bio.SeqUtils.GC` in favour of `gc_fraction`; compute GC inline if you hit that.
- The templates as SnapGene `.dna` files (paths can be relative, e.g. `../foo.dna`).
- The primer sequences (5′→3′). Case-insensitive; lowercase tails are fine.

## Core model

- **N fragments = N templates.** Each fragment is one PCR reaction with its own
  template and primer pair; templates may repeat (point at the same file).
- A primer's 3′ region anneals to the template; its 5′ non-templated part is the
  **HR arm**. Two fragments join where `suffix(A) == prefix(B)` ≥ `--min-arm` bp.
- For **mutagenesis**, the single linear product self-circularises through the
  overlap between its two ends.

## How to run

The script ships next to this `SKILL.md`. Run it by its full path inside the
skill directory (e.g. `~/.claude/skills/hr-clone-validate/hr_clone_validate.py`
or `~/.codex/skills/hr-clone-validate/hr_clone_validate.py`) while staying in the
user's working directory, so relative `.dna` paths resolve. Below,
`hr_clone_validate.py` stands for that full path.

Assembly (each `--fragment` = `LABEL[@template.dna] FWD=SEQ REV=SEQ`):

```bash
python hr_clone_validate.py \
    --fragment VECTOR@vector.dna  VecF=<seq> vecR=<seq> \
    --fragment INSERT@insert.dna  insF=<seq> insR=<seq>
```

Use `--template default.dna` for fragments written without an `@template`.

Self-HR mutagenesis (one template, one pair):

```bash
python hr_clone_validate.py --template plasmid.dna --mutagenesis MutF=<seq> MutR=<seq>
```

Demos (no user inputs needed):

```bash
python hr_clone_validate.py            # 3-fragment assembly demo (one .dna)
python hr_clone_validate.py --demo-mut # deletion mutagenesis demo (one .dna)
```

Options: `--min-arm N` / `--max-arm N` (defaults 15 / 20 — the ClonExpress
design window for homology per junction), `--seed N` (default 15, 3′-anchor
seed for in-silico PCR). Exit code `0` = valid circular product found, `1` =
not. An over-spec arm is reported as a warning, not a failure, so it does not
change the exit code — read the junction table.

## Interpreting the output

1. **IN-SILICO PCR** — per fragment: amplicon length, where each primer binds,
   primer length / template-match length / whole-primer Tm / GC, and the 5′ tail
   (= HR arm; `(none, fully templated)` means the whole primer matches template).
2. **ANNEALING TEMPERATURE** — per fragment, each primer's Tm and the recommended
   Ta (lower primer Tm − 5 °C, clamped 50–72 °C).
3. **RECOMBINATION** — YES/NO, the assembly order, per-fragment orientation
   (`as-given` / `revcomp`), every junction's HR-arm length + sequence, and the
   assembled circular size (compared to the template when all fragments share one
   circular template). On failure it prints the best overlap per junction so you
   can see which arm is too short. An arm longer than `--max-arm` is tagged
   `<<< OVER SPEC` with a warning block.

## Designing a primer set (not just checking one)

When the user asks you to *design* primers for subcloning, work in this order.

**1. Read both ends of every vector before choosing anything.** Dump each
template's features, then translate the region you intend to replace. Establish:
where the ATG is, which tag is N- vs C-terminal, the exact linker sequence, and
where the stop codon lives. Construct names lie; the sequence does not.

**2. Cut the backbone so the stop codon stays in the vector.** For an
N-terminally tagged vector, linearise *at* the stop codon of the CDS you are
removing rather than after it. The stop then falls inside the downstream 15–20 bp
homology arm, so every insert reverse primer inherits a stop for free and you
never spend primer bases on one. For a C-terminal tag there is no stop to keep —
the insert must stay in frame into the linker.

**3. Check the frame arithmetic explicitly.** `(junction - ATG)` must be divisible
by 3 on the vector side, and the insert length must be divisible by 3. Assert it
in code; do not eyeball it.

**4. Watch for a missing initiator Met.** Many tagged source clones omit Met1
(the CDS is a fusion, so it starts at residue 2). That is correct for an
N-terminal tag — and *deliberately* so, since re-adding the ATG creates an
internal start codon that can express untagged protein. For a C-terminal tag the
insert is at the N-terminus and the forward primer must supply `ATG`. Say which
you did and why.

**5. Put all homology on the insert primers.** Keep the backbone primers fully
templated. One backbone primer pair then serves *every* construct made in that
vector, and the insert primers carry the 15–20 bp arms. For a truncation series
this collapses enormously: if all forward primers share one vector arm and all
reverse primers share another, `N` forwards × `M` reverses generate the whole
matrix. State the matrix in the hand-off.

**6. Size the annealing region by Tm, not by length.** Grow the templated 3′
portion until Tm ≥ ~59–60 °C, preferring a 3′ G/C clamp, and cap the whole oligo
at 60 nt so standard desalted synthesis works. AT-rich boundaries may need
35–40 nt; that is fine. Keep a single Ta that works for every reaction
(lowest annealing-region Tm − 5 °C) so the user runs one PCR program.

> The Ta that `hr_clone_validate.py` prints for an insert fragment is based on the
> **whole** primer including the HR tail, which is only correct from cycle 3
> onward. Quote a Ta derived from the **annealing region** instead.

> **This rule does NOT carry over to around-the-horn mutagenesis.** There the 5'
> "arm" is not a foreign tail — it is the plasmid's own sequence with a few bases
> changed, so nearly the whole primer anneals from cycle 1. Setting Ta from the 3'
> portion alone can put it ~5 °C too low. Use the Tm of the full annealed stretch,
> and run the first reaction as a gradient.

**7. Pick arm length adaptively within 15–20 bp.** Choose the shortest length
that clears the reaction temperature comfortably (see the Tm guidance below).

**8. Deliver the primers as a TSV, not inside the `.dna`.** `name<TAB>sequence`,
one row per primer, ready for SnapGene's primer-list import. See the delivery
section.

## Delivering the product `.dna` files

`snapgene_reader` only reads. Use `snapgene_writer.write_dna()` to emit the
assembled plasmid. Build the product so its origin matches the parent vector's
(`vector[:cutR] + insert + vector[cutF:]`) — the map then reads like the parent.
Carry vector features across with the right offset, drop any feature spanning the
excised region, and add the insert plus the whole fusion ORF.

```python
import sys; sys.path.insert(0, "<skill dir>")
from snapgene_writer import write_dna
write_dna(path, product, features, topology="circular", description=...)
# 0-based, end-exclusive throughout
```

### Do not write the primers into the `.dna`. Emit a TSV.

Write **features** into the `.dna`; deliver the **primers as a two-column TSV**
and let the user import it:

```
name<TAB>sequence          # exactly SnapGene's own primer-list format
```
```
SnapGene -> Primers -> Import Primers from a List...
```

SnapGene then computes the binding sites and the Tm itself, which is the only way
to get numbers that agree with what the user sees on screen. Do this even when the
primers are perfectly matched — one route for every primer beats two.

Why not write them in:

- **Nothing you store gets corrected.** SnapGene rebuilds a primer's binding site
  only when that primer is edited and saved, not on open. A wrong `location`,
  `hybridizedRange` or Tm persists and is displayed as fact.
- **The Tm cannot be reproduced for the primers that matter.** `snapgene_tm()`
  is good to ~0.6 °C on a perfectly matched primer, but a mutagenic primer needs
  the full nearest-neighbour mismatch treatment, and *tandem* mismatches — which
  is what an Ala codon swap usually makes — have no parameters in Biopython at
  all. An imported primer sidesteps the whole problem.
- A primer that is merely *annotated* is read-only decoration anyway; one that is
  *imported* lands in the user's primer list, where they can use it.

The writer still takes `primers=` and the format notes below still hold — keep
them for reading other people's files, for a `.dna` that must stand alone with no
SnapGene step, and for auditing. They are no longer the default path.

### The one-base trap

SnapGene uses **different coordinate conventions in different blocks**:

| block | XML | python slice |
|---|---|---|
| Features | `Segment range="a-b"` | `seq[a-1 : b]` — **1-based** start |
| Primers | `location="lo-hi"`, `hybridizedRange` | `seq[lo : hi+1]` — **0-based** start |

Applying the feature convention to the primer block shifts every primer **+1 nt**.
SnapGene will not complain, and it will not quietly fix it either: see the note
below on when it recomputes. `snapgene_writer.py` handles both conversions; pass
plain 0-based/end-exclusive coordinates and never hand-roll the arithmetic.

### What SnapGene stores is authoritative — it does not re-derive on open

**SnapGene recomputes a primer's binding site only when you edit that primer and
save**, not when the file is opened. Confirmed by the lab: a primer with a wrong
`location` kept it until the primer itself was touched and the file saved, at
which point SnapGene rebuilt the site (and turned up three further low-Tm matches
it had never been told about).

Two consequences, both the opposite of what you might assume:

- A wrong `location`, `hybridizedRange` or Tm **persists and is displayed**. It is
  not a cache that self-heals — treat the block as the answer, not as a hint.
- Omitting the `<BindingSite>` block does **not** make SnapGene work the position
  out for you. The primer sits in the file with no binding site until someone
  opens it and edits each primer by hand. `binding_site=False` exists for that
  rare case; it is not the way to avoid committing to a number.

So write the Tm, and write it in SnapGene's convention — `snapgene_tm()`, which is
what the writer uses when `tm` is not given. Storing a Tm from another convention
leaves two different numbers for one primer in one file.

A primer added through that import carries a `dateAdded` attribute; one written
in by a script does not. That is how you tell, in any `.dna`, whether a stored Tm
is SnapGene's own number or something a tool asserted — worth checking before you
calibrate anything against a file.

### Storing a MUTAGENIC primer (one that does not fully match the plasmid)

A cloning primer annotated on its finished product matches over its whole length,
so it is one fully hybridized component. A **site-directed mutagenesis primer
annotated on the wild-type plasmid does not** — it carries the mutation, so it has
internal mismatches. Writing it as a single full-length component is a false claim
about the file, and `audit_dna.py` flags it.

Use the helper; do not hand-roll the component list:

```python
from snapgene_writer import write_dna, mismatch_components
comps = mismatch_components(wt_plasmid, start, end, primer_seq, strand)
primers.append(dict(name="K255A-F", seq=primer_seq, start=start, end=end,
                    strand=strand, tm=61.6, components=comps))
```

The conventions it implements were read off genuine SnapGene files (312 primers in
a lab `.dna`, 496 mismatched binding sites):

| | how SnapGene stores it |
|---|---|
| a run of matched bases | `<Component hybridizedRange="lo-hi" bases="..."/>` |
| a run of mismatched bases | `<Component bases="GC"/>` — **no** hybridizedRange |
| two adjacent mismatches | **one merged** Component (`bases="GC"`), never two 1-base ones |
| `annealedBases` | the matched bases only — mismatched bases are left out |
| `location` | the **hybridized span** (`min..max` hybridizedRange), *not* the primer's footprint |
| a `-` strand primer | components in primer 5'→3' order = **descending** coordinates, bases revcomp'ed |

**`location` is the trap here.** An internally mismatched base is a substitution:
it still occupies a template coordinate, so the hybridized span happens to equal
the primer length and the distinction is invisible. Unpaired bases at a
**terminus** are a dangling tail and fall *outside* `location` — a 35 nt primer
whose 5' 27 nt do not match has `location` spanning 8 bases, not 35. Get this
wrong and the bad span stays in the file, displayed as fact, until someone edits
that primer in SnapGene and saves. The writer derives `location` from the
components, so do not pass a footprint and expect it to be used.

`audit_dna.py` deliberately skips multi-component sites ("partial / mismatched
site, not our concern"), so a clean audit does **not** prove a mutagenic primer is
right. Check those separately: concatenating every component's `bases` must
rebuild the primer exactly, and each hybridized component must match the template
at its stated range.

### Verify, and do not verify circularly

```bash
python audit_dna.py "constructs/*.dna"              # placement audit
python audit_dna.py --convention genuine_file.dna   # re-derive the conventions
```

A checker that reuses the writer's own convention proves nothing — it will pass a
file that is uniformly off by one. The ladder that actually works:

1. `hr_clone_validate.py` on every construct — all junctions 15–20 bp, no OVER SPEC.
2. Re-simulate PCR **from the primer strings alone**, assemble by overlap, and
   compare base-for-base with the written file.
3. Translate each fusion ORF and check the insert against the UniProt reference
   (`rest.uniprot.org/uniprotkb/<acc>.json`).
4. Re-parse each `.dna` with two independent readers (`snapgene_reader` **and**
   `Bio.SeqIO.parse(f, "snapgene")`).
5. `audit_dna.py` — and derive the convention from *genuine* SnapGene files, not
   from your own output. Note it deliberately skips multi-component (mismatched)
   binding sites, so on a file that does carry primers it proves less than it
   looks; the default TSV route avoids the question.
6. Check the TSV against the product: every primer must be found on it, on the
   expected strand (a mutagenic primer only after applying its own edit).

Also write a `.gb` alongside each `.dna` as a format-independent fallback, and say
plainly whether the files were ever opened in SnapGene itself. (SnapGene's
`--convert` CLI is non-functional in some builds — it exits 0 and writes nothing,
even for genuine files — so a failed conversion does not indicate a bad file.)

## Guidance for the agent

- **Always confirm what the insert actually contains.** Primers may amplify only
  part of a template (e.g. a tag, not the whole gene). After a successful
  assembly, check the amplicon's template coordinates against the template's
  feature annotations and tell the user what the product really encodes — don't
  assume the construct name equals the insert.
- If a primer fails to anneal, `pcr()` raises; report which primer and on which
  template, and suggest checking the template choice or the 3′ binding region.
- If recombination is NO, point to the junction whose overlap is below
  `--min-arm` and suggest lengthening that primer's 5′ HR arm to ~15–20 bp.
- **The arm window is 15–20 bp, both ends.** The ClonExpress manual specifies
  15–20 bp of homology per junction, so 15 is a floor *and* 20 is a ceiling.
  Do not go over 20 bp to fix a weak junction. If an arm's Tm is too low, **move
  the junction** to a better-balanced stretch of sequence — the arm's position
  is free, its length is not. Report an `OVER SPEC` warning to the user rather
  than quietly accepting it.
- **Check each arm's Tm against the reaction temperature, not just its length.**
  ClonExpress Ultra One Step V2 (C115/C116) runs at **50 °C** for 5–30 min;
  older ClonExpress II (C112, Exnase II) runs at 37 °C. A 20 bp arm at 40 % GC
  has a Tm near 48 °C — below a 50 °C reaction. Ask which kit is in use, compute
  each arm's Tm, and aim for a comfortable margin over the reaction temperature.
  V2's 2 × CE Mix is explicitly more tolerant of arm GC content than earlier
  kits, so GC-rich arms are less of a concern there than low-Tm ones.
- This is a sequence-level prediction only — no PCR efficiency, primer-dimer, or
  secondary-structure modelling.
