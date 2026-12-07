# HCT116 regrowth-signature cross-validation (Punzi et al. 2025 scRNA-seq)

Re-analysis of public single-cell RNA-seq of HCT116 cells exposed to FOLFOX or FOLFIRI
(Punzi et al., *Nat Commun* 2025;16:1291), testing whether the "translation-high / mitosis-low"
state reported by Nakano et al. (*Cell Death Discov* 2025;11:282) appears during or after drug exposure.

## Main findings

1. **During 2-week exposure (LT) the hypothesis H2 is rejected.** Cells that are translation-high and
   mitosis-low are rarer in treated samples than in the untreated control, in every depth bin, both
   replicates and all three thresholds (e.g. 4,000–8,000 genes: control 9.1%, treated 0–0.8%).
2. **Surviving cells are p53-target-high, translation-low and mitosis-low.** The p53 rise appears from
   8 h and replicates in both biological replicates.
3. **Five weeks after withdrawal (DH) such cells are more frequent than in the control**
   (15 of 16 depth-bin comparisons; post-hoc exploration, single DH control).
4. Per-sample scoring, depth-mixed comparisons and whole-cluster gene sets each reversed a conclusion;
   the analysis choices below avoid all three.

## Data

Download the processed `.h5ad` files into `data/` from BioStudies/ArrayExpress:

| Accession | Replicate | Files | Samples |
| --- | --- | --- | --- |
| E-MTAB-12950 | rep2 | `HCT116_<CTRL|FOLFOX|FOLFIRI>_<8H|16H|LT|DH>_2.h5ad` | all 12 |
| E-MTAB-12949 | rep1 | `HCT116_<...>_<...>.h5ad` (no suffix) | 10; no CTRL_LT / CTRL_DH |

Base URL: `https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/950/E-MTAB-12950/Files/` (rep2) and
`.../E-MTAB-/949/E-MTAB-12949/Files/` (rep1). Example (Windows PowerShell, resumable):

```
curl.exe -fL -C - --retry 50 --retry-all-errors -O "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/950/E-MTAB-12950/Files/HCT116_CTRL_LT_2.h5ad"
```

The two accessions are independent biological replicates; DH = 5 weeks after drug withdrawal;
rep1 CTRL_LT/CTRL_DH were not sequenced (single-cell isolation failed). All three points were
confirmed by the original authors (personal communication, Nov 2026).

## Environment

Python 3.12. `pip install -r requirements.lock.txt` for the exact versions used
(`requirements.txt` lists the top-level packages only).

## Run order

| Script | What it does | Main outputs |
| --- | --- | --- |
| `00_verify.py` | Checks every `.h5ad` in `data/` opens (detects truncated downloads) | console |
| `genesets_paper.py` | Gene sets from Nakano et al. Table S2 (C0, C2, C3, C4, ...) | imported by others |
| `05_rescore.py` | LT, rep2: joint scoring of the three samples, H2 with fixed CTRL_LT baseline, C3 decomposition | `qc_counts.csv`, `result_H2_joint.csv`, `result_C3_decomp.csv` |
| `06_replicate.py` | LT and DH, rep1 + rep2 joint scoring; depth-binned differences and H2 | `rep_qc.csv`, `rep_bybin.csv`, `rep_H2.csv` |
| `07_timecourse.py` | 8h, 16h, LT, DH; both replicates where present; depth-binned differences | `tc_qc.csv`, `tc_bybin.csv`, `scores_tc_joint.csv.gz` |
| `fig3_timecourse.py` | Figure 3 (time course) from `07` outputs | `fig3_timecourse.png` |

Run every script from the repository root (they read `./data` and write outputs to the current folder).
Reference copies of the CSV outputs are in `results/`.

**Which numbers are reported.** The main text of the report uses the five-sample joint scoring of
`06`/`07` (both replicates on one scale). `05` (rep2 LT only) is a sensitivity analysis and gives the
same conclusions. `07` merges the 200–300 and 300–500 bins into 200–500 to keep enough cells at 8h/16h.

`archive/` holds superseded scripts (`01_inspect.py`, `03_score_v3.py`, `04_score.py` = per-sample scoring),
kept to document how the analysis changed. They are not used for any conclusion.

## Analysis choices

- QC: >200 detected genes and <20% mitochondrial counts; `normalize_total(1e4)` + `log1p`.
- Scores: `scanpy.tl.score_genes` run **jointly** on all samples compared at a timepoint, so reference
  genes are shared. Per-sample scoring (`04`) gives non-comparable scales and is not used for conclusions.
- Depth: detected genes per cell differ ~19-fold between samples. All comparisons are made within
  depth bins (200–300, 300–500, 500–1,000, 1,000–4,000, 4,000–8,000, 8,000+), and a bin is used only
  when both groups have ≥30 cells.
- H2 cell: translation score ≥ control 75th percentile **and** mitotic score ≤ control 25th percentile,
  control = same timepoint, same depth bin, same replicate when available (else rep2). Thresholds
  20/25/30% are reported.
- Statistics: one culture per condition and replicate, so results are descriptive (cell counts,
  fractions, score differences); conclusions require the same direction in both replicates.

## Pre-specified vs post-hoc

H2 (LT) was fixed before analysis. Four decisions were made after seeing results and are reported as such:
joint scoring instead of per-sample scoring; depth-binned comparisons only; adding `C3_no_p53`;
applying the H2 definition to DH (exploratory).

## Citation

If you use this code, please cite the original data (Punzi et al. 2025) and the signature source
(Nakano et al. 2025). A report of this analysis is in preparation.

## License

MIT
