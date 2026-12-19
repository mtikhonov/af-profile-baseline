# TASK — a site-independent baseline for AlphaFold-based generator comparison

You are setting up a small, self-contained research repository. This file is authoritative. Read it
fully before writing code. **Where a decision is required that this file does not settle, stop and
ask rather than assuming.** Several such decisions are flagged explicitly below.

---

## 1. The question

AlphaFold2's confidence score, mean pLDDT, is widely used to judge whether a generative model of a
protein family produces good sequences. Papers compare generator A against generator B by this
score and conclude that A is the better model.

Nobody reports where a **trivial baseline** sits on that scale. The baseline of interest is the
site-independent profile model: draw each position's residue independently from that position's
amino-acid frequencies in the family alignment. It has no couplings between positions and is known
experimentally to produce non-folding sequences (Socolich et al., Nature 437:512, 2005, for the WW
domain).

If a published generator comparison spans, say, 73 to 91 pLDDT points, and the profile baseline
sits at 88, then the metric's usable range for comparing generators is a few points rather than
ninety. That is a fact about the instrument, and anyone using it should know it.

**This is instrument characterisation, not a claim that anyone made an error.** Frame all output
that way.

## 2. The specific target

Reproduce the AlphaFold scoring protocol of:

> Sgarbossa, Lupo & Bitbol, *Generative power of a protein language model trained on multiple
> sequence alignments*, eLife 12:e79854 (2023). DOI 10.7554/eLife.79854.
> Code: https://github.com/Bitbol-Lab/Iterative_masking

They compare MSA Transformer against bmDCA (a Potts model) across 14 Pfam families. Their
Appendix 1, Table 2 reports median pLDDT per family. **Critically, they supply the full natural
family MSA as context to AlphaFold for every sequence scored, whichever generator produced it.**
This is not single-sequence inference.

A second paper scores generators on the same 14 families with a sequence-distributional metric:

> Yeo & Bepler, *Generating from target protein distributions using virtual contexts*, NeurIPS 2026
> workshop preprint. Their Table 4 gives per-family Seq-FID, including a **profile (site-independent)**
> column. Their pools are "up to 12,000 sequences, reweighted at θ=0.2".

### Pilot family: PF02518 (HATPase_c)

Chosen because: model length ~111 residues, so it tests the long-chain regime; it has the largest
published pLDDT gap in the panel (MSA Transformer 91.0 against low-temperature bmDCA 73.6, a
17.4-point lead), so the metric demonstrably has range there; and bmDCA's unusually low score
leaves room for a baseline to land somewhere informative.

**Run this one family only.** Do not expand to the other thirteen without being asked.

## 3. Deliverables

A repository, `af-profile-baseline`, laid out roughly as:

```
README.md
configs/pf02518.yaml
data/               # GITIGNORED: raw downloaded alignments, large, local only
artifacts/          # COMMITTED: the exact inputs to the scoring run, small
  pf02518_context.a3m            the natural MSA supplied to AlphaFold
  pf02518_profile.fasta          generated query sequences
  pf02518_natural_holdout.fasta  positive-control queries
src/
  build_pool.py      # obtain and reweight the family alignment  (local, Stage 1)
  fit_profile.py     # θ=0.2 weighted profile; sample sequences  (local, Stage 1)
  make_queries.py    # write artifacts/                          (local, Stage 1)
  run_fold.py        # the Colab entry point                     (Colab, Stage 2)
  analyse.py         # parse outputs, summarise, compare to published numbers
notebooks/colab_run.ipynb
results/             # summary CSVs only, committed
handoff/REPORT.md    # what was done, what was decided, what was found
```

**Where each stage runs.** Stage 1 runs locally, on the author's machine, because it downloads data
and the Codex Cloud proxy does not reach EBI, RCSB or Google Storage. Stage 2 runs in Colab, which
has a GPU.

**The interface between them is `artifacts/`.** Stage 1 emits small committed files; Stage 2 reads
only those. Raw alignments stay in `data/` and never enter git or Colab. This guarantees that the
sequences and context MSA scored on the GPU are byte-identical to the ones that passed the Stage 1
assertions, rather than re-derived and possibly different.

`.gitignore` must contain at least `data/`, `out_*/`, `*.pdb`, `*.cif`, `*.pkl`, `__pycache__/`.
Do **not** ignore `*.a3m` — the context alignment is tracked.

`run_fold.py` must be runnable as a single command from a Colab cell with a config path, and must
re-print the Stage 1 assertion summary from `artifacts/` before touching the GPU.

## 4. Stage 1 — no GPU, and it must pass before Stage 2 runs

**4.1 Reproduce the pool.** Obtain the PF02518 alignment Sgarbossa used. Their data statement cites
MSAs from Pfam and from https://github.com/matteofigliuzzi/bmDCA. **Decision required: which source
and which preprocessing. Determine it from their paper and code; if it remains ambiguous, stop and
ask.** Record the exact provenance in the README.

**4.2 Reweight at θ=0.2.** For each sequence, weight = 1 / (number of sequences at ≥80% identity to
it, itself included). Report the pool size, Meff, and the ratio.

Note: Yeo & Bepler's Table 4 lists an "Neff" per family (59,189 for PF02518) that exceeds their
stated pool cap of 12,000, so their Neff is probably computed on the full family rather than the
subsampled pool. **Do not assume. Determine which, and say which you used.**

**4.3 Fit the profile.** Weighted per-column amino-acid frequencies, with a stated regularisation
scheme. Treat gap handling explicitly: say whether gaps are a 21st state, and whether generated
sequences carry gaps that are then stripped.

**4.4 Sample.** Draw sequences independently per position. **Decision required: how many. Match
whatever Sgarbossa generated per family if determinable; otherwise ask.**

**4.5 Assertions, printed, before any GPU time:**

- generated length distribution versus natural: median, IQR, Kolmogorov-Smirnov distance
- per-column marginals of the generated set versus the weighted profile — these must match closely;
  any systematic deviation is a bug
- identity to nearest natural sequence, per generated sequence: median and range, against a
  reference set of stated fixed size
- near-copy rate: fraction at ≥90% identity to any pool sequence. Expect ~0. If it is not ~0, stop.

**4.6 Optional but strongly recommended validation.** Compute Seq-FID for your profile samples the
way Yeo & Bepler describe — Fréchet distance between Gaussians fitted to ESM2-650M mean-pooled
embeddings, reduced to 16 principal components, against a held-out natural reference of N=500,
after length-filtering. Their published value for PF02518 profile is **2.374**, with a null of
0.049. Landing near 2.374 is strong evidence your profile construction matches theirs. This needs
no GPU beyond embedding, and it is the only independent check available that the baseline is the
same object.

## 5. Stage 2 — GPU, in Colab

Score the profile-generated sequences under Sgarbossa's protocol.

**Decisions required, all to be resolved from their paper and code, and asked about if unclear:**
- how the natural family MSA is supplied to AlphaFold (format, depth, any subsampling)
- number of models, recycles, whether templates are enabled, random seeds
- how mean pLDDT is computed per sequence and how summarised across sequences (they report medians)
- the reference structure used for RMSD, and how RMSD is computed

Score the same way they did and report the same summary statistic they did, so the number is
directly comparable to their table. Also report the mean as a secondary diagnostic.

**Run a positive control in the same batch:** a set of natural PF02518 sequences held out of the
profile-fitting pool, scored identically. If the naturals do not score in the expected range, the
protocol has not been reproduced and the profile number means nothing. Report the control first.

## 6. What to report

A single table placing the profile baseline next to the published numbers:

| arm | median pLDDT | source |
| --- | --- | --- |
| MSA Transformer | 91.0 | Sgarbossa, Appendix 1 Table 2 |
| bmDCA (low T) | 73.6 | Sgarbossa, Appendix 1 Table 2 |
| natural held-out | ? | this work, positive control |
| **profile (site-independent)** | **?** | this work |

Plus the Stage 1 assertions, the Seq-FID validation if run, and the RMSD analogue if the reference
structure question is resolved.

State plainly that the published values are quoted from the paper and were not regenerated, so the
comparison is between your measurement and their reported summary, not between two measurements
made the same day.

## 7. Working instructions

- Commit summary CSVs and the report. **Never commit PDB or PAE outputs** — hundreds of predictions
  is gigabytes.
- One script, end to end, with the assertions of §4.5 as hard gates. Every error in the predecessor
  project came from a multi-step manual pipeline where an intermediate looked fine and was not.
- Open every file you parse and check its format rather than assuming. Pfam Stockholm uses case and
  dots to distinguish match states from insertions; collapsing them silently destroys sequence
  register.
- When a file-writing step is involved, use a context manager and verify by reading the file back
  and counting rows. A previous run in this project delivered a truncated CSV because a buffer was
  never flushed.
- Do not invoke research, literature-review or report-writing skills. Write plain Markdown.
- Prose in `handoff/REPORT.md`: short sentences, no hedging adjectives, numbers with units. State
  what was decided and why, especially every decision flagged above.

## 8. Explicitly out of scope

- The other thirteen families
- Single-sequence inference
- Regenerating MSA Transformer or bmDCA sequences
- Any claim about whether the generated sequences fold
