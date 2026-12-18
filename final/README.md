# PCA and F-statistics (Popli & Peter): analysis workflow

A Snakemake workflow that regenerates every figure, table and quoted number of `paper/main.tex` and
`paper/supplement.tex`, from simulations and the AADR v66.p1 Human Origins release.
All paths are relative to this folder or set in `config/`; no rule or script contains an absolute path.

## Setup

1. **Software.** Create the conda environment and the R library with the packages that are not on conda:
   ```bash
   conda env create -f workflow/envs/environment.yml       # pca-revision: python, snakemake 7, msprime, R, eigensoft
   conda activate pca-revision
   export R_LIBS_USER=$PWD/rlib && Rscript workflow/envs/install_rlib.R   # slendr 1.6.0, admixtools 2.0.10, readr 2.1.5
   Rscript -e 'library(slendr); init_env(uv = TRUE)'       # slendr's Python backend, once
   ```
   Exact package builds: `workflow/envs/full_environment.lock.txt`. numpy should use an optimized BLAS
   (OpenBLAS or MKL); with the reference BLAS the EM fits are about 50 times slower.
2. **Data.** The Human Origins release is not redistributable. Download AADR v66.p1 (HO) and place
   `HO.ind`, `HO.anno`, `HO.snp` and `v66.p1_HO.geno` in `data/aadr_v66p1/`, or set `paths: aadr:` (below).
   Without it, set `aadr: enabled: false` to build the simulation figures only.

## Running

Run every command from this folder.

```bash
snakemake -n                                            # dry run: list the jobs
snakemake --profile profiles/local                      # everything (days on one machine)
snakemake --profile profiles/local fig3                 # one figure
snakemake --profile profiles/local numbers              # results/numbers.csv
snakemake --profile profiles/local --configfile config/smoke.yaml   # small test of every simulation rule (minutes)
```

Adjust `cores` and `mem_mb` in `profiles/local/config.yaml` to the machine.
To keep data and intermediates elsewhere, copy `config/local.example.yaml` to `config/local.yaml`
(git-ignored), set its paths and add `--configfile config/local.yaml`.

## Outputs

| Folder | Contents | In git |
|---|---|---|
| `results/figures/` | every figure as PDF and PNG | yes |
| `results/tables/` | the tables behind each figure, Table S1, checks | yes |
| `results/numbers.csv` | every number quoted in the text (id, value, source file) | yes |
| `results/seeds.csv` | every seed used (all derive from `global_seed`) | yes |
| `work/` | simulations and per-replicate estimates (about 25 GB) | no |

## Figures, tables and rules

Short names build one item: `snakemake fig3`, `snakemake figS2`, `snakemake tableS1`.

| Item | Short name | Figure rule | Main upstream rules |
|---|---|---|---|
| Fig 1 | `fig1` | `plot_fig1` | `simulate_graph`, `fig1_matrices` |
| Fig 2 | `fig2` | `plot_fig2` | `simulate_tenpop`, `example_replicate_pcs`, `estimate_complete`, `estimate_f3_x8`, `admixtools2_*`, `table_fig2_f3` |
| Fig 3 | `fig3` | `plot_fig3` | `estimate_complete`, `table_fig3` (A–F); `estimate_missing_f4`, `admixtools2_missing_f4`, `quartet_coverage`, `table_figS2`, `table_coverage`, `f4_missing_panels` (G–J) |
| Fig 4 | `fig4` | `plot_fig4` | `random_graphs`, `simulate_graph`, `admixtools2_graph`, `estimate_graph`, `table_graphs` |
| Fig 5, 6 | `fig5`, `fig6` | `plot_human_origins` | `build_panels`, `pca_panel`, `smartpca`, `admixtools2_panel`, `group_heterozygosity`, `figure_data_panels` |
| Fig S1 | `figS1` | `plot_figS1` | `example_replicate_pcs` |
| Fig S2 | `figS2` | `plot_figS2` | `mask_scenario_A/B`, `estimate_missing_f2`, `admixtools2_missing_f2`, `table_fig3` |
| Fig S3 | `figS3` | `plot_figS3` | `table_graphs` |
| Fig S4, S5, S6, S8 | `figS4` ... | `plot_human_origins` | as Figs 5 and 6 |
| Fig S7 | `figS7` | `plot_figS7` | `pseudohaploid_panel`, `reference_trace`, `figure_data_pseudohaploid`, `compare_pseudohaploid` |
| Fig S9 | `figS9` | `plot_figS9` | `outgroup_f3_mds` |
| Table S1 | `tableS1` | `tableS1` | `build_panels` |
| hcPCA = ADMIXTOOLS 2 | | `table_equality` | `equality_check` |
| Quoted numbers | `numbers` | `numbers` | all tables above |

Rule files (`workflow/rules/`) follow the analysis: `common.smk` (folders, seeds, replicate sets),
`simulate.smk`, `tenpop.smk` (complete data), `missing_data.smk`, `graphs.smk`, `human_origins.smk`,
`figures.smk` (one rule per figure) and `numbers.smk`. Model and run settings are in `config/config.yaml`.

## Methods notes

- **Seeds.** Every simulation, mask and bootstrap seed is SHA-256(`global_seed`|stage|keys); `results/seeds.csv` lists them.
- **Missing data.** Pairwise-complete hcPCA and PPCA use the observed-site-corrected covariance A/N. PPCA-EM refits
  the EM at every number of PCs q; its covariance is the mean of predicted products over all SNPs plus the mean of
  observed minus predicted products over jointly observed SNPs. hcPCA-EM subtracts the heterozygosity term from the
  same matrix. With all PCs the EM reproduces the data, so both use the pairwise-complete covariance.
- **Human Origins.** Individual-level hcPCA uses the pairwise observed-site-corrected covariance; PPCA uses PPCA-EM.
  Plot sign conventions: `resources/aadr/plot_signs.csv`.
