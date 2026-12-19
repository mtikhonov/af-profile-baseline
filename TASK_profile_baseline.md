# TASK — a site-independent baseline for AlphaFold-based generator comparison

This file is authoritative and replaces all earlier versions. Read it fully before writing code.
**Where a decision is required that this file does not settle, stop and ask rather than assuming.**

---

## 1. The question

AlphaFold2's mean pLDDT is used to judge whether a generative model of a protein family produces
good sequences. Papers compare generator A against generator B on that score and conclude A is
better. Nobody reports where a **trivial baseline** sits on that scale: the site-independent profile
model, which draws each position's residue independently from that position's frequencies in the
family alignment, has no couplings between positions, and is known experimentally to produce
non-folding sequences (Socolich et al., Nature 437:512, 2005).

This is **instrument characterisation, not a claim that anyone made an error.** Frame all output
that way.

## 2. The target

> Sgarbossa, Lupo & Bitbol, *Generative power of a protein language model trained on multiple
> sequence alignments*, eLife 12:e79854 (2023).

Published for **PF02518 (HATPase_c)**, Appendix 1 Table 2, medians over 200 sampled sequences per
arm with SD in parentheses:

| arm | pLDDT |
| --- | --- |
| Natural | **88.0 (6.0)** |
| MSA Transformer | 91.0 (6.3) |
| bmDCA λ=0.001 T=0.33 | 73.6 (2.3) |

Only the natural row matters for this pilot. It is the protocol check.

Their RMSD column is inert — natural sequences give 4.1 Å against the family's own reference
structure and every arm sits between 3.9 and 4.7. **Do not reproduce the RMSD pipeline.**

**Run this one family only.**

## 3. What is already settled

From `handoff/provenance.md`, already in this repo. Do not redo this work.

- **Alignment**: the Figliuzzi archive distributed via `matteofigliuzzi/bmDCA`, at
  `msa/PF02518/msa.txt`, numeric format whose first line reads `80714 111 21` (rows, columns,
  alphabet size, gap = state 0). The same alignment is available as aligned FASTA at
  `Bitbol-Lab/Phylogeny-MSA-Transformer`, `data/Pfam_full/msa/PF02518.fasta`, 10,158,854 bytes.
  **Decision required: which copy to use.** Verify they decode to the same matrix if you use the
  FASTA.
- **Reweighting**: θ=0.2, meaning weight = 1/(number of sequences at ≥80% identity, self included).
  Published Meff is 59,189 against 80,714 rows, so Meff/M = 0.73 and reweighting is nearly a no-op
  here. If your computed Meff is far from 59,189, something is wrong.
- **Context**: the whole 80,714-row natural alignment, supplied for every query including synthetic
  ones.
- **Natural queries**: drawn from the alignment itself, with no holdout, so each natural query sat
  inside its own context. **Match that.** Do not construct a held-out pool.
- **Not recoverable**: their AlphaFold implementation, settings, and per-sequence pLDDT reduction.
  No scoring code was released. The natural arm reproducing 88.0 is the only available check.

## 4. Deliverables

```
README.md
configs/pf02518.yaml
data/               # GITIGNORED: raw alignment, local only
artifacts/          # COMMITTED, small
  context.fasta       the natural alignment, aligned, as scored against
  queries_profile.fasta    40 profile samples
  queries_natural.fasta    20 natural sequences
src/
  build_pool.py     # fetch + reweight          (local, Stage 1)
  fit_profile.py    # profile + sampling        (local, Stage 1)
  make_a3m.py       # A3M construction + assertions   (both stages)
  run_fold.py       # Colab entry point         (Stage 2)
  analyse.py        # parse, summarise
notebooks/colab_run.ipynb
results/            # summary CSVs only
handoff/REPORT.md
```

**Stage 1 runs locally** (it downloads data; the Codex Cloud proxy does not reach these hosts).
**Stage 2 runs in Colab** (GPU).

**Do not commit the A3M files.** Sixty files of ~10 MB each would be 600 MB in git. Commit the
context alignment once plus the query sequences, and have `make_a3m.py` build the A3M files in both
places. Print a checksum of each built A3M in Stage 1 and again in Stage 2, and compare — the two
builds must be identical.

`.gitignore` must contain at least `data/`, `a3m/`, `out_*/`, `*.pdb`, `*.cif`, `*.pkl`,
`__pycache__/`.

## 5. Stage 1 — local, no GPU

1. **Pool.** Obtain and decode the alignment. Report row count, column count, and the alphabet
   mapping used.
2. **Reweight** at θ=0.2. Report Meff and Meff/M. Compare to 59,189.
3. **Fit the profile.** Weighted per-column amino-acid frequencies with a stated regularisation
   scheme. State explicitly whether gaps are a 21st state and whether generated sequences carry
   gaps.
4. **Sample 40** sequences, drawing each position independently.
5. **Select 20 natural sequences** at random from the alignment, with a recorded seed.
6. **Build the A3M files** — see §6, the highest-risk step.
7. **Assertions, all printed:**
   - ungapped query length distribution, profile arm and natural arm separately: median, IQR,
     Kolmogorov–Smirnov distance between them. Gappier queries turn more of the context into
     lowercase insertions, so a systematic difference here is a confound and must be visible
     before Stage 2
   - per-column marginals of the generated set vs the weighted profile; any systematic deviation is
     a sampling bug
   - identity of each generated sequence to its nearest natural: median and range
   - near-copy rate, fraction at ≥90% identity to any pool sequence. Expect ~0. If not, **stop**.

## 6. A3M construction — treat as the highest-risk step

ColabFold supplies a custom MSA through the input file itself: from `colabfold_batch --help`, under
`--msa-mode`, *"Using an A3M file as input overwrites this option"*, and the positional `input`
accepts *"a directory with FASTA/A3M files"*. So the context is delivered as **one A3M per query**,
query first, context after. No MSA server is contacted.

A3M is anchored on the query:

- The **first sequence is the query, with no gap characters at all.**
- A column where the query has a residue is a **match column**: others carry an uppercase residue
  or `-`.
- A column where the query has a **gap** is an **insertion column**: others' residues there become
  **lowercase** and the column is not an alignment position. Sequences gapped there contribute
  nothing.

Profile samples will have gaps where naturals have residues, so this conversion is unavoidable.
Getting it wrong produces a context misaligned with the query that looks perfectly well-formed,
depresses every score, and would be read as "the profile scored badly."

Note that AlphaFold discards the *identity* of lowercase residues during featurisation, keeping only
a per-position deletion count. The insertion content is therefore nearly inert for scoring — but it
must still be correct, because getting it wrong shifts the match columns and misaligns everything.

**Assertions on every A3M, by reading the file back. All three are hard gates:**

1. **Query line**: contains no `-` and no lowercase.
2. **Residue preservation**: uppercasing a context row and removing dashes reproduces that row's
   original ungapped sequence from the alignment, exactly. Lowercase letters are residues and must
   not be stripped — removing them would discard real insertions.
3. **Match-column register**: for every context row, uppercase count plus dash count equals the
   query's ungapped length. This is the check that catches a misaligned context.

## 7. Stage 2 — Colab, GPU

Sixty queries: 40 profile, 20 natural.

```
colabfold_batch a3m/ out/ \
    --data /content/drive/MyDrive/colabfold_weights \
    --skip-output msa,plots,pae_json
```

Defaults already match what we want — `--templates` off, `--num-relax 0`, `--amber` off,
`--model-type auto` giving `alphafold2_ptm`, `--rank auto` giving pLDDT. `--num-models` defaults
to 5.

**Run one query first.** An 80,714-row A3M is a ~10 MB file and may be slow or memory-hungry to
parse. Confirm a single prediction completes and produces a sane pLDDT before launching 60.

Per sequence, take mean pLDDT over residues of the top-ranked model. Report the median across
sequences per arm, plus SD, to match their summary. Also report the mean as a diagnostic.

## 8. What to report

| arm | n | published | this work |
| --- | --- | --- | --- |
| natural | 20 | 88.0 (6.0) | ? |
| **profile** | 40 | — | **?** |

**Report the natural arm first.** If it does not land near 88.0, the protocol has not been
reproduced and the profile number means nothing — say so rather than reporting it anyway.

The pilot is answering one question: is the profile number near the natural one, or far below it?
Precision beyond that is not needed and should not be pursued.

## 9. Working instructions

- Commit summary CSVs and the report. **Never commit A3M, PDB or PAE files.**
- Assertions in §5.7 and §6 are hard gates. Every error in this project's predecessor came from a
  multi-step pipeline where an intermediate looked fine and was not.
- Open every file you parse and check its format rather than assuming.
- Use a context manager for every file write, then read the file back and count rows. A previous
  run delivered a truncated CSV because a buffer was never flushed.
- Do not invoke research, literature-review or report-writing skills. Write plain Markdown.
- `handoff/REPORT.md`: short sentences, numbers with units, every decision stated.

## 10. Out of scope

Everything not listed above. In particular: the other thirteen families, single-sequence inference,
regenerating MSA Transformer or bmDCA sequences, RMSD, Seq-FID, the Git-LFS Potts parameters, and
any claim about whether the generated sequences fold.
