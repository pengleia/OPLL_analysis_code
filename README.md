# OPLL integrative transcriptomic analysis — analysis code

Code accompanying the manuscript on ossification of the posterior longitudinal ligament (OPLL),
covering virtual (in silico) transcription-factor perturbation, cross-context validation, and
figure assembly.

## Data sources (public, accessed via GEO)

| Accession | Assay | Role |
|---|---|---|
| GSE69787 | bulk RNA-seq | principal discovery dataset |
| GSE188760 | bulk RNA-seq | auxiliary tissue-level trend validation |
| GSE241505 | single-cell RNA-seq | cell-state mapping, communication, trajectory, fibroblast reclustering, regulon analysis |
| GSE188759 | bulk RNA-seq | orthogonal osteogenic-differentiation context (directional comparison) |
| GSE183752 | bulk RNA-seq | disease-neighborhood context |
| GSE83569 | microarray (cyclic tensile strain) | mechanically perturbed context |

No raw or controlled data are redistributed here; all datasets are available from GEO.

## Repository layout

```
scripts/
  virtual_knockout/
    virtual_knockout_HES1.py        # in silico HES1 perturbation
    virtual_knockout_extended.py    # extended all-TF module screen + null model
  cross_context_validation/
    扩展验证_新队列.R                # cross-cohort validation (downloads from GEO)
    扩展验证_新队列_v2.R             # cross-cohort validation (loads local files)
  figures/
    split_figures.py                # split composite figures into panels
    recompose_figure4.py            # recompose figure 4
    recompose_figure4_v2.py
    recompose_figure4_v3.py
    upgrade_figure4.py
    polish_MB.py                    # figure polishing
```

## Environment

- Python 3.10 (numpy, pandas, anndata, matplotlib, scikit-learn, Pillow)
- R 4.3.3 (GEOquery, limma, pheatmap, pROC)

## Notes on reproducibility

- Several scripts contain absolute local paths (e.g. `/Users/...`). Update `out_dir`/`FDIR`/`BASE`
  to your own working directory before running.
- Random seeds used in the manuscript analyses are documented in the Methods section.

## To be added before release

The following core scripts are not yet included in this repository and must be added so that the
manuscript's "analysis code" statement is fully supported:

- bulk differential expression (DESeq2) for GSE69787 / GSE188760 / GSE188759
- single-cell preprocessing, clustering, and annotation (Scanpy) for GSE241505
- cell–cell communication analysis (CellChat)
- trajectory inference (DPT) and fibroblast-focused reclustering
- motif-pruned pySCENIC regulon analysis
- GENIE3-style (ExtraTrees) network reconstruction and feed-forward-loop analysis
- module-level AUC scoring (pROC)

## License

MIT — see `LICENSE`.
