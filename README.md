# lncProt

Code for **Genomic context links promoter architecture and transcriptional diversity in human lncRNAs**.

The analyses relate GENCODE v46 lncRNA genomic context to promoter architecture, transcriptional support and output, expression restriction and conditional responses, and documented functional evidence. These are distinct evidence layers. Promoter activity does not establish RNA function, expression associations do not establish causal regulation, and curated functional or disease records reflect documented evidence and ascertainment. Cross-species annotation matches describe evidence conditional on mapping and annotation coverage, rather than transcript birth dates or identity-aware orthology.

## Repository layout

- `scripts/` contains analysis modules 01–92 and focused correction/validation utilities. Numeric order is a guide to dependencies, not an executable all-pipeline workflow.
- `scripts/pylib/` contains shared progress, path guards, sequence, liftover, age-evidence and factor-name helpers.
- `figure_build/` contains the current Python panel builders `fig1_v9.py` through `fig6_v9.py`, `supp_v9.py`, `func_annot_fig.py`, the plate compositor `build_plates_v9.py`, and the lncRNA-universe correction `make_tf_ltr_null.py`.
- `R/` and `figures/` preserve historical plotting and chapter-composition code. They do not define the current figure release. Earlier figure-producing analysis modules are also retained for provenance.

Raw data, reference mirrors, generated results, figure outputs, manuscripts, manuscript builders, submission packages, private source snapshots and internal review reports are not distributed with this revision.

## Requirements and setup

Use an existing environment with Python 3.10 or later, numpy, pandas, scipy, matplotlib, scikit-learn, statsmodels, patsy, pyarrow, Pillow and openpyxl as required by the selected module. The corrected matching and partner analyses require SciPy with `false_discovery_control`, and the matching module uses the statsmodels GLM `predict(..., which="linear")` API. Historical R plots require R 4.4 and their listed packages. External tools include bedtools, MEME/FIMO, UCSC liftOver, Ghostscript and Poppler `pdfinfo`. Some modules use Singularity and SLURM. This repository does not install dependencies or supply data.

```bash
cp config.example.sh config.sh
# Edit reference, database, interpreter and container paths for your environment.
# Optionally export LNCPROT_DIR before sourcing to select a separate working tree.
source config.sh
```

`config.sh` exports `LNCPROT_DIR` and `WORKDIR`, defaulting to the directory containing the config file. `scripts/pylib/progress.py` reads `LNCPROT_DIR`, then `WORKDIR`, and otherwise uses the repository root. It does not parse shell configuration. Source the config before running modules. Most current figure builders read `LNCPROT_DIR` and otherwise use their file location. A few focused analysis utilities use the repository root directly, so keep their inputs under that root when using them.

Shared reference, database and container defaults under `/media/share/resource` describe the original cluster's read-only resources. Adapt these input paths to your system and keep references read-only. Outputs belong in the working tree. The example interpreter defaults to `python3`; select the existing environment needed by each module. Some retained historical modules have additional local cohort, resource or tool assumptions that must be configured before use. Private cohort data are not provided.

## Analysis dependencies and corrected expression

The early modules build annotations and genomic classes (01–04), promoter features (05–08), transcriptional support and matched controls (09–12), and tissue/disease expression outputs (13). Later modules add comparative, single-cell, perturbation, disease, robustness and prediction analyses. Inspect each module's input contract before running it. Progress helpers record stage status and failures, but do not constitute a universal dependency scheduler or completion cache.

The corrected **`results/expression_v46/` outputs are mandatory for the current expression analyses and figures**. Xena Toil source values are already `log2(TPM+0.001)`. Corrected module 13b decodes those values before constructing `log2(TPM+1)` caches. Module 13c computes tissue specificity on TPM-scale tissue means. Historical `results/tissue_disease/` expression caches must not substitute for these corrected outputs.

`config.example.sh` sets `LNCPROT_EXPRESSION_RESULTS="$WORKDIR/results/expression_v46"`. Modules 13b–13e support that isolated output root, and 13f produces focused downstream corrected summaries. Mode C of module 24 supplies corrected expression scores. Modules 91b and 92 provide corrected functional-evidence matching and partner enrichment. The age correction uses `pylib/age_evidence.py` with modules 34E and 48 and focused downstream checks. Some validation utilities additionally compare historical backup snapshots; those optional comparisons require separately retained local files that are not part of the public code release.

## Current figures

The current specification comprises **11 plates and 49 panels**: six main figures and five supplementary figures. Panel sources are generated under `figure_build/work/panels_v9/` at their intended physical widths. Once the required results exist, run the Python sources from the repository root:

```bash
for n in 1 2 3 4 5 6; do
    "$PY" "figure_build/fig${n}_v9.py"
done
"$PY" figure_build/supp_v9.py
"$PY" figure_build/func_annot_fig.py
"$PY" figure_build/build_plates_v9.py \
    Figure1 Figure2 Figure3 Figure4 Figure5 Figure6 \
    SupplementaryFigure1 SupplementaryFigure2 SupplementaryFigure3 \
    SupplementaryFigure4 SupplementaryFigure5
```

Figure 5 and the Figure 6 expression-score panel require `LNCPROT_EXPRESSION_RESULTS`. Supplementary expression panels explicitly read `results/expression_v46/` and do not fall back to historical caches. Functional matching panels read corrected module 91b outputs. `make_tf_ltr_null.py` recalculates the saved TF contingency results within the lncRNA universe before building the relevant Figure 3 panel.

The compositor exports 600 dpi raster plates as PDF, PNG and TIFF under `manuscript_package/figures/plates/`, and copies individual vector panel PDFs plus raster derivatives under `manuscript_package/figures/panels/`. Composite PDFs are raster plates. `LNCPROT_ASSEMBLY_DIR` selects the assembly JSON output directory; the example config uses `figure_build/work/assembly/`. Assembly records include source panel checksums and panel placement. All these generated outputs are excluded from git.

## Revision provenance and verification limits

This source revision synchronizes corrected analysis modules and the current v9 Python figure sources used for manuscript revision v49. It retains historical analysis and plotting code, removes tracked Python bytecode, and makes the central project-root configuration portable. Manuscript construction, packaging and backup scripts are excluded because they depend on private document snapshots and are outside this code release.

Syntax checks and focused synthetic age/matching checks can validate code structure and selected invariants. They do not demonstrate successful execution of the full pipeline, reproduce data-dependent numerical results, or validate all final figure exports. Full reproduction requires the documented public inputs, suitable compute environments and module-specific resources. Local cohort comparisons and snapshot-dependent validation cannot be reproduced from this code checkout alone.

## Contact

Ence Yang (yangence@pku.edu.cn), Peking University Health Science Center.
