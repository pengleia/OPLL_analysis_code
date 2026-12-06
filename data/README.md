# data/

Placeholder directory for input data.

Raw and processed datasets are not redistributed in this repository. Download them from GEO
(see the accession table in the top-level `README.md`) and point the scripts to this directory,
or update the paths inside each script.

Prepared inputs expected by the scripts include:

- `GSE83569_series_matrix.txt.gz` — for `scripts/cross_context_validation/扩展验证_新队列_v2.R`
- `GSE106253_series_matrix.txt.gz` — idem
- processed single-cell objects (`.h5ad`) for the trajectory / regulon analyses
