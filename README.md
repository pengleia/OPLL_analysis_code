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
  bulk/
    01_bulk_differential_expression.R   # Welch t test on log2 CPM + BH FDR (GSE69787, GSE188760)
  singlecell/
    01_qc_clustering_annotation.py      # Scanpy QC, clustering, markers, OPLL-dominant clusters
    02_trajectory_dpt.py                # diffusion pseudotime + qPCR-candidate prioritization
    03_fibroblast_recluster.py          # fibroblast reclustering + 7 refined states + fine pseudotime
    04_cell_communication.py            # CellChat-style curated ligand-receptor communication
  network/
    01_pyscenic_motif_pruned.py         # GRNBoost2 + cisTarget motif pruning + AUCell
    02_genie3_feedforward.py            # GENIE3-style (ExtraTrees) network + feed-forward matrix
  modules/
    01_module_level_auc.R               # module-level ROC AUC (pROC) for the three signatures
  virtual_knockout/
    virtual_knockout_HES1.py            # in silico HES1 perturbation
    virtual_knockout_extended.py        # extended all-TF module screen + null model
  cross_context_validation/
    扩展验证_新队列.R                    # cross-cohort validation (downloads from GEO)
    扩展验证_新队列_v2.R                 # cross-cohort validation (loads local files)
  figures/
    split_figures.py                    # split composite figures into panels
    recompose_figure4.py                # recompose figure 4
    recompose_figure4_v2.py
    recompose_figure4_v3.py
    upgrade_figure4.py
    polish_MB.py                        # figure polishing
```

## Environment

- Python 3.10 (numpy, pandas, anndata, scanpy, scikit-learn, matplotlib, Pillow; arboreto/pySCENIC/ctxcore for the network scripts)
- R 4.3.3 (GEOquery, limma, pheatmap, pROC)

## Notes on reproducibility

- Several scripts contain absolute local paths (e.g. `/Users/...`). Update `out_dir`/`FDIR`/`BASE`
  (or export `OPLL_BASE`) to your own working directory before running.
- Random seeds used in the manuscript analyses are documented in the Methods section.
- Scripts under `scripts/bulk`, `scripts/singlecell`, `scripts/network`, and `scripts/modules`
  were **reconstructed** from the manuscript Methods and archived intermediate tables; each file
  header states this explicitly. The reconstructed bulk step reproduces the archived GSE69787
  results exactly (1,221 up / 1,222 down) and the archived GSE188760 gene-level calls; the
  single-cell, communication, and network scripts must be re-run and cross-checked against the
  archived outputs before release. The refined fibroblast-state marker panels and the three
  module signatures were recovered from archived annotation files and should be verified.

## To be added before release

- verified module signature definitions (`signature_genes.csv`) if different from the defaults
- GSE188759 / GSE183752 / GSE83569 loaders required for the remaining module-AUC rows
- curated ligand-receptor database used for the communication analysis (full table)

## License

MIT — see `LICENSE`.
