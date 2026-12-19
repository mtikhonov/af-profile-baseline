# PF02518 (HATPase_c) data and scoring provenance

**The natural alignment is identifiable. Exact scoring equivalence remains unverified.** Sgarbossa, Lupo & Bitbol used a Pfam full alignment distributed through bmDCA. It has 80,714 rows and 111 aligned positions. They scored 200 randomly selected rows per arm with the whole natural alignment as context. The published generation code does not specify how they ran AlphaFold or reduced its outputs.

This review uses the [eLife version of record](https://elifesciences.org/articles/79854) ([publisher XML](https://github.com/elifesciences/elife-article-xml/blob/master/articles/elife-79854-v2.xml)), its [figures and appendix tables](https://elifesciences.org/articles/79854/figures), and the [archived generator release](https://doi.org/10.5281/zenodo.7684052). All scores below are published values. No alignment was downloaded in full and no scores or weights were recomputed.

## 1. Natural alignment and preprocessing

**High confidence in the source and dimensions. Moderate confidence in the upstream filtering history.**

- In Methods, *Datasets*, Sgarbossa et al. identify the deep alignments as those of Lupo et al. with PF13354 excluded. Appendix 1, Table 5 gives PF02518 length 111, raw depth 80,714 and effective depth 59,189. The data statement distinguishes the alignment archive from the [bmDCA software](https://github.com/ranganathanlab/bmDCA) used for fitting.
- [Lupo et al. (2022), Methods, Datasets](https://pmc.ncbi.nlm.nih.gov/articles/PMC9588007/) trace the older full alignments to the December 2017 Figliuzzi archive. Their Pfam 34.0 list omits PF02518. The text says six families but names five, so the list alone is ambiguous. Independent evidence resolves the source. The [bmDCA PF02518 file](https://github.com/matteofigliuzzi/bmDCA/blob/e1d93fadb55fa24e2597ef8b24dd0b028adf5fb3/msa/PF02518/msa.txt#L1) at the revision cited by eLife starts with `80714 111 21`. I checked only a 91-byte range. The [README, lines 35–39 and 51](https://github.com/matteofigliuzzi/bmDCA/blob/e1d93fa/README.md#L35-L51) defines row count, length and alphabet size, including gap state 0.
- The authors also distribute an [aligned natural FASTA](https://github.com/Bitbol-Lab/Phylogeny-MSA-Transformer/blob/b3d911148335bf19f8647d9726c28106f32cb2a5/data/Pfam_full/msa/PF02518.fasta) in Lupo's repository. Git metadata identifies blob `08da0cc4aa25c693f4cdf43846da8a90e4917366`. The separate PF02518 truncation to 500 of 658 rows in Lupo concerns the Pfam 35.0 **seed** experiment. Their ≥10% row-gap exclusion concerns the newly built Pfam 34.0 group. Neither rule is established for this archived full alignment.
- [Figliuzzi et al. (2018), Materials and Methods, Protein Families, Table 1](https://academic.oup.com/mbe/article/35/4/1018/4815777) report removing rows with **more than 50 alignment gaps**. This is a count. At 111 sites that leaves at least 61 non-gap positions. Their under-200-site criterion selects families. It is not an individual sequence length cut.
- The [v1.0 FASTA reader, lines 34–38, 67–77 and 92–103](https://github.com/Bitbol-Lab/Iterative_masking/blob/v1.0/Iterative_masking/core.py#L34-L103) strips lowercase letters, dots and asterisks, then permits a row limit during tokenization. This describes generator input handling. It gives no numerical column gap threshold or evidence of a PF02518 pool cap.
- Sgarbossa's *Datasets*, Eq. 8, sums inverse neighborhood counts over all rows. Neighbors include self and have normalized Hamming distance strictly below 0.2. For 111 aligned positions this allows at most 22 mismatches. This statistic measures redundancy without deleting similar rows.

**Open questions**

- Which original Pfam release and accession revision produced the archived alignment? The archive date identifies a snapshot, not a Pfam release number.
- Were any additional column gap-fraction, coverage, length, identity, duplicate or ambiguous-residue filters applied upstream? How were match columns selected?
- Which physical copy and row order entered the 2023 run? Are the numeric and FASTA matrices identical after decoding? No row-wise comparison or run manifest was available here.

## 2. Generation versus structural scoring

**High confidence.** See eLife Figure 1 caption, Methods on iterative masking and parameter choice, *Sampling sequences from Potts models*, *Scoring individual sequences*, and Appendix 1, Tables 2 and 5.

For each deep family each generator yielded as many rows as the natural alignment. MSA Transformer used uniform random batches without replacement until all input rows had been used. The main run used masking probability 0.1 and 200 iterations. The two Potts arms each started with one independent initialization per output row.

| PF02518 arm | Rows in alignment | Random structural sample | In Table 2 |
| --- | ---: | ---: | --- |
| Natural | 80,714 | 200 | Yes |
| MSA Transformer | 80,714 | 200 | Yes |
| bmDCA, λ = 0.01, T = 1 | 80,714 | 200 | No |
| bmDCA, λ = 0.001, T = 0.33 | 80,714 | 200 | Yes |

The three generated sets total 242,142 rows, counting any repeats. The 200 scoring queries per arm are distinct from the 200 masking iterations. Natural queries were sampled from the natural alignment. A separate natural holdout is not documented.

**Open questions.** Which row IDs and sampling seeds were used? Was sampling with replacement? Did both structural metrics use precisely the same rows? Were failed predictions replaced or excluded?

## 3. AlphaFold context

**High confidence in the supplied context. File construction and internal depth remain unknown.** In *Scoring individual sequences*, final paragraph, the authors specify the entire natural family alignment for both structural scores across all arms. Thus the common source context was the 80,714-row alignment, even for synthetic queries. The additional synthetic-context experiment concerned PF00072 only. The 200-row sample sets the query count, not the context depth.

**Open questions.** What input format and conversion were used? Was there a separate file per query? How was the query inserted, aligned or ungapped? Were columns with query gaps removed? Were natural self-hits or duplicates retained? Were additional searches run? What clustering, row limits or random subsampling occurred inside AlphaFold, and did the actual feature rows vary by query?

## 4. AlphaFold implementation and settings

**High confidence in the attribution only.** *Scoring individual sequences* cites [Jumper et al. (2021)](https://doi.org/10.1038/s41586-021-03819-2). The paper's *Data availability* links [Iterative_masking v1.0](https://github.com/Bitbol-Lab/Iterative_masking/tree/v1.0) for generation. Its [core.py, lines 44–50](https://github.com/Bitbol-Lab/Iterative_masking/blob/v1.0/Iterative_masking/core.py#L44-L50) loads MSA Transformer. Neither that module nor the [later core.py](https://github.com/Bitbol-Lab/Iterative_masking/blob/5176a7a179df0867c788233a23fed308a549a191/Iterative_masking/core.py) provides an AlphaFold scoring routine. The v1.0 tag identifies the generator.

**Open questions.** Which AlphaFold implementation, wrapper, commit, weights and preset were used? How many models, predictions per model, ensembles and recycles? Were templates enabled, and if so with what cutoff? Was relaxation enabled and which coordinates were scored? Which random seeds, model ranking and selection rules were used?

## 5. pLDDT aggregation

**High confidence in the across-sequence summary. Per-sequence reduction is unresolved.** Figure 1 and *Scoring individual sequences* describe one confidence score per sampled sequence. Appendix 1, Table 2 explicitly reports the median across sequences with standard deviation in parentheses. Its bmDCA column is the low-temperature arm.

| PF02518 | pLDDT median (SD), points | RMSD median (SD), Å |
| --- | ---: | ---: |
| Natural | 88.0 (6.0) | 4.1 (0.9) |
| MSA Transformer | 91.0 (6.3) | 3.9 (0.5) |
| Low-temperature bmDCA | 73.6 (2.3) | 4.7 (1.1) |

**Open questions.** Was the sequence score an arithmetic mean over all query residues? Which residues, masks and output field were used? Was a single ranked prediction used or were several combined, and in what order? Did the outlier removal described for Figure 1 legibility affect Table 2? Which SD convention was used?

## 6. RMSD reference and calculation

**High confidence in the PDB entry. Moderate confidence in the selection rationale.** Appendix 1, Table 5 gives [3G7E](https://www.rcsb.org/structure/3G7E), resolution 2.20 Å. *Scoring individual sequences* and the eLife author response on structural similarity describe comparing each predicted structure to a common experimental family reference. Table 2 reports the results above.

[Lupo et al., Datasets](https://pmc.ncbi.nlm.nih.gov/articles/PMC9588007/) describe X-ray structures corresponding to sequences in the full alignments, with R-free values spanning 0.13–0.29. Their [contact notebook, lines 53 and 114–118](https://github.com/Bitbol-Lab/Phylogeny-MSA-Transformer/blob/b3d911148335bf19f8647d9726c28106f32cb2a5/Contact_prediction_phylogeny.ipynb#L53-L118) explicitly associates PF02518 with 3G7E chain A. [Lines 178–203](https://github.com/Bitbol-Lab/Phylogeny-MSA-Transformer/blob/b3d911148335bf19f8647d9726c28106f32cb2a5/Contact_prediction_phylogeny.ipynb#L178-L203) compute contact distances. This is evidence for the earlier reference mapping only.

**Open questions.** How was 3G7E chosen among candidates? Did the 2023 RMSD run use chain A and which domain boundaries? How were homologous sites, gaps, missing coordinates and alternate conformers handled? Which atoms, weights, fitting and evaluation subsets, superposition algorithm, outlier rules and software were used?

## Yeo & Bepler cross-check

**High confidence that the training pools differ and that the reported Neff values describe the full families. The calculation history is unresolved.**

[Yeo & Bepler, p. 3, Natural proteins](https://www.openprotein.ai/papers/vcontext-preprint.pdf#page=3) identify the same 14 families. Their models share a training or conditioning pool capped at 12,000 rows per family with θ = 0.2 reweighting. [Table 4, p. 9](https://www.openprotein.ai/papers/vcontext-preprint.pdf#page=9) specifies two disjoint held-out natural samples of 500 each for reference and null. PF02518 has profile Seq-FID 2.374 and null 0.049. These are separate from the eLife structural scores.

Comparing by accession, **all 14 of 14** length and Neff pairs in Table 4 match eLife Appendix 1, Table 5, including PF02518 (111, 59,189). Eleven Neff values exceed 12,000. Under eLife Eq. 8 each row contributes at most one because it counts itself. A 12,000-row pool therefore cannot yield 59,189 by that definition. The identifiable source statistic is the effective depth of the 80,714-row alignment. The preprint does not establish a fresh calculation by Yeo & Bepler. The exact effective depth of their capped pool is unknown.

**Open questions.** Did they copy the full-family statistics or recompute them? Was the parent matrix exactly the same archive revision? What was the actual PF02518 training count, and which rows and seeds defined the split? Were weights computed before or after holdout and capping, and how were they used for sampling or fitting? What identity and gap conventions were used? [Appendix B, p. 8](https://www.openprotein.ai/papers/vcontext-preprint.pdf#page=8) says internal reweighting was disabled for the bmDCA refit, which does not resolve how the shared pool was drawn.

The published medians provide comparison targets. A claim of exact protocol reproduction would require the missing AlphaFold input preparation, run configuration and structural scoring details.

## Availability of the original PF02518 generated sequences

**Drop both rescoring arms under §5 of the updated brief.** The public sources checked below yield no authenticated rows from either requested 2023 generator pool. This leaves 40 profile queries and 20 natural queries, 60 total. The natural median of 88.0 is the only remaining protocol check. Agreement there cannot establish that the same settings reproduce 91.0 and 73.6 on generated sequences.

| Question about the eLife experiment | Publicly obtainable? |
| --- | --- |
| 20 MSA Transformer rows | **No.** No released PF02518 iterative-masking output found. |
| 20 bmDCA rows at λ = 0.001, T = 0.33 | **No.** No low-temperature sequence file found. |
| Original fourth arm at λ = 0.01, T = 1 | **No verified release.** An earlier parameter-matched equilibrium dataset is available. Reuse is unconfirmed. |
| Identities of the 200 rows actually scored per arm, including natural | **No public record found.** Figure 1 and Methods specify random sampling. No query list, row indices or reproducible selection seed surfaced. |

These conclusions concern access to the authors' original pools. Even a fresh sample of 20 from either original pool would suffice for §5 without knowing the exact 200. The missing pools independently rule out that option. Private copies may exist.

### 1. Zenodo publication archive

[Record 7684052](https://doi.org/10.5281/zenodo.7684052) lists one file, `Bitbol-Lab/Iterative_masking-v1.0.zip` (37,307 bytes). I verified MD5 `0334894855db1c7fd0168a763a560424` and inspected all 23 files inside revision `d0ed065`. The main files are `Iterative_masking/core.py` (35,019 bytes), `00_core.ipynb` (48,348), `index.ipynb` (2,289) and `README.md` (1,259), with documentation and packaging files. The notebooks contain no PF02518 results. **MSA Transformer generation code only, zero released PF02518 sequences from any arm.**

### 2. eLife supplementary material and data availability

The live [figures page](https://elifesciences.org/articles/79854/figures) returned an access challenge. I checked the [publisher's v2 article XML](https://github.com/elifesciences/elife-article-xml/blob/master/articles/elife-79854-v2.xml), [PMC article and Data availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC10038667/) and [PMC file inventory](https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=PMC10038667.1/). Sizes below refer to PMC copies.

- The only separate supplementary document is the reporting checklist, `elife-79854-mdarchecklist1.pdf` (191,561 bytes, publisher name `elife-79854-mdarchecklist1-v2.pdf`).
- Seven main figures and 14 figure supplements are images. The structural comparisons appear in `elife-79854-fig1.jpg` (187,280 bytes) and `elife-79854-fig1-figsupp1.jpg` (150,486 bytes). Figure 1 covers natural and all three synthetic arms. Appendix 1, Table 2 omits default-temperature bmDCA. The article PDF is `PMC10038667.1.pdf` (5,920,735 bytes).
- The statement points to Zenodo for generation code, Pfam and Figliuzzi for input alignments, and Ranganathan lab for bmDCA software. **Zero released PF02518 generated rows.** No sequence file or source-data table links plotted scores to individual queries.

### 3. GitHub and sibling repositories

I searched the default-branch file inventories of all 27 public [Bitbol-Lab repositories](https://github.com/orgs/Bitbol-Lab/repositories) for PF02518, HATPase, paper identifiers and relevant output names. File sizes are in bytes. No full alignment was downloaded.

**[Iterative_masking](https://github.com/Bitbol-Lab/Iterative_masking/tree/5176a7a179df0867c788233a23fed308a549a191)** has one public branch, `master`. Its only FASTA is `examples/PF00072.fasta` (10,436,756), a different family. The [v1.0 release](https://github.com/Bitbol-Lab/Iterative_masking/releases/tag/v1.0) has no separately attached assets. [Issue 1](https://github.com/Bitbol-Lab/Iterative_masking/issues/1) concerns input alignments. **Zero PF02518 sequences from any arm.**

**[Phylogeny-MSA-Transformer](https://github.com/Bitbol-Lab/Phylogeny-MSA-Transformer/tree/b3d911148335bf19f8647d9726c28106f32cb2a5/data)** contains genuine PF02518 alignments for [Lupo et al. (2022), Methods, Eq. 9 and both Potts sampling sections](https://pmc.ncbi.nlm.nih.gov/articles/PMC9588007/). Counts below use the published full depth and same-depth sampling design, corroborated by file sizes and short FASTA header ranges, without recounting entire files.

| Path under `data/` | Bytes | Format and interpretation |
| --- | ---: | --- |
| `Pfam_full/msa/PF02518.fasta` | 10,158,854 | Aligned FASTA, 80,714 natural rows |
| `Synthetic_data/equilibrium/msa/PF02518.fasta` | 9,847,108 | Aligned FASTA, 80,714 independent Potts samples, λ = 0.01 and unit temperature |
| `Synthetic_data/tree/msa/PF02518.fasta` | 9,835,998 | Aligned FASTA, 80,714 tree-related Potts samples, outside the eLife arms |
| `Synthetic_data/MSA_Transformer_subsample_labels/PF02518.txt` | 267,996 | Text labels for contact inference, zero sequences |

Lupo's acceptance probability in Eq. 9 uses the unscaled energy difference, equivalent to T = 1. Sgarbossa's *Sampling sequences from Potts models* credits the earlier sampling method and implementation. It does not establish reuse of those particular draws. **The equilibrium FASTA is a candidate for the fourth arm only.** The [contact notebook, line 268](https://github.com/Bitbol-Lab/Phylogeny-MSA-Transformer/blob/b3d911148335bf19f8647d9726c28106f32cb2a5/Contact_prediction_phylogeny.ipynb#L268) explains that labels 0–9 select ten subalignments for contact prediction. They neither encode Transformer-generated sequences nor identify AlphaFold queries.

Two other leads yielded zero qualifying rows. [Fine-tuning-MSA-Transformer, README line 36](https://github.com/Bitbol-Lab/Fine-tuning-MSA-Transformer/blob/main/README.md#L36) links to tree-generated sequences for a different experiment. [Phylogeny-contact-inference](https://github.com/Bitbol-Lab/Phylogeny-contact-inference/tree/main/21states/data_example) contains NumPy score matrices such as `bmDCA_scores/PF02518_bmDCA_scores_apc.npy` (98,696 bytes), with no sequence records in those matrices.

**Open questions for the authors.** Are the original generated alignments or scored query files available privately? Was the 2022 equilibrium file reused unchanged? Were the sampled row IDs or seeds retained?
