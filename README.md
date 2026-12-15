# get_gemma_data.nf

## Purpose

This Nextflow pipeline downloaded the single-cell RNA-seq query datasets of the annotation benchmark from Gemma. For each study it fetched the expression matrices (MEX), the cell type assignments and the sample metadata, then wrote AnnData (h5ad) files with one file per study or per sample. `bin/get_gemma_meta.py` built the sample metadata table (`metadata/<study>/<organism>/<study>_sample_meta.tsv`) that the manuscript used.

## Manuscript outputs

The pipeline drew no figure itself. Its h5ad files and sample metadata were the query inputs of the annotation benchmark (annotation-benchmark, evaluation_summary.nf) and of psychENCODE-reanalysis (Figure 4). Tables S1 to S4 read `study_lists/query_datasets_table.tsv`. The output directory name records the settings of each run; the mouse queries used author-submitted cell types in per-sample mode, and the PsychENCODE cohorts used the defaults:

```bash
nextflow run main.nf -profile conda --study_names study_lists/study_names_human.txt
nextflow run main.nf -profile conda --study_names study_lists/study_names_mouse.txt --author_submitted true --process_samples true
nextflow run main.nf -profile conda --study_names study_lists/psychencode.txt
```

Add `-profile conda,test` for a small end-to-end test on one mouse study (GSE231868).

## Sample metadata

This repository holds no sample metadata and no per-sample outputs; `.gitignore` excludes them. To obtain the metadata, follow METADATA.md at METADATA.md in the Zenodo data record (https://doi.org/10.5281/zenodo.25254640).

## Gemma credentials

`nextflow.config` reads `GEMMA_USERNAME` and `GEMMA_PASSWORD` from the environment. We set them from the OS keystore before each run, for example `export GEMMA_PASSWORD=$(secret-tool lookup service gemma user "$GEMMA_USERNAME")` on Linux or `security find-generic-password -s gemma -w` on macOS; no credential is stored in the repository. The pipeline queried the Gemma staging server, which needs an account. The public Gemma REST API (https://gemma.msl.ubc.ca/rest/v2) serves the anonymously visible studies without credentials. The pipeline passes the credentials to `curl` and `get_gemma_meta.py` on the command line, so they appear in the `.command.sh` files of the Nextflow work directory; delete `work/` after a run on a shared system.

## Paths and software

Site paths live in `config/paths.env` (`WORKSPACE`, `CONDA_ENVS`). An environment variable of the same name overrides each value; Python reads them through `bin/repo_paths.py` and shell scripts through `config/load_paths.sh`. Nextflow reads conda environments from `--conda_envs` (default `CONDA_ENVS`, else `$HOME/anaconda3/envs`). Create the environment with `conda env create -f envs/scanpyenv.yml`. The download step calls `gemma-cli-staging`. The default executor is SLURM (`nextflow.config`).

## Outputs

Each run writes to `<study list>_author_<bool>_process_samples_<bool>/` with `mex/`, `cell_type_assignments/`, `metadata/`, `metadata_standardized/`, `unique_cells/`, `h5ad/` and `small_samples/` (samples with fewer than 50 cells). Gene identifiers were mapped with `meta/gemma_genes.tsv`.

## Related code

The annotation pipeline, PavlidisLab/sc-annotation-pipeline (Apache-2.0, release v2.2.0), is a separate repository.

## License and citation

We release this code under the MIT License (`LICENSE`). Cite it with `CITATION.cff`.

## Citation
Each GitHub release of this repository is archived on Zenodo with a DOI (see the Zenodo badge or search Zenodo for the repository name); cite the release you used and the manuscript "Large-scale reference-guided cell type re-annotation of single-cell brain data" (Schwartz, Poirier-Morency and Pavlidis). The tables behind the figures and the sample metadata are in the Zenodo data record https://doi.org/10.5281/zenodo.25254640.
