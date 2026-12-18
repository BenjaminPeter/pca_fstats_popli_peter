# Intermediate statistics (version 1.2)

Per-replicate statistics written by the workflow in `pipeline/` (its `work/` folder), copied here so that every figure and quoted number can be traced back without rerunning the simulations. The folder layout is the same as in `work/`. Simulated genotypes, EIGENSTRAT genotype panels (`*.geno`, `*.snp`) and smartpca parameter files are left out. The workflow regenerates them exactly from the fixed seeds in `pipeline/config/config.yaml`.

| Folder | Contents | Used for |
|---|---|---|
| `est/sp{50,200,500,1000}/mu{0,0.01,0.05}/run*/` | Ten-population simulations, one folder per replicate (100 replicates at split-time scaling 1000, 20 otherwise). F-statistics from classical PCA, PPCA, hcPCA and ADMIXTOOLS 2 for complete data (`complete/`), for missing data in scenarios A and B (`missing_f2_*`, `missing_f4_*`, `at2_*missing*`), the outgroup tests (`f3y.csv`, `at2y_*`), SNP coverage per quartet (`coverage_B.csv`) and the hcPCA/ADMIXTOOLS 2 equality check (`equality.csv`) | Figs 2, 3, Supplementary Fig. S2 |
| `graphs/graphs.json`, `graphs/depth{100,300,1000}/k{0,1,2}/g*/` | 900 random admixture graphs: graph definitions (JSON), per-replicate F-statistics estimates and true values | Fig. 4, Supplementary Fig. S3 |
| `panels/` | Inputs of individual figure panels (Fig. 1 covariance and eigenvalues, Fig. 2 example replicate, the F4 panels of Fig. 3G–J as an R object) | Figs 1–3 |
| `aadr/panels/` | Membership of the three Human Origins panels (West Eurasian, worldwide, ancient) and their pseudo-haploid versions: EIGENSTRAT `.ind` files, panel tables and summaries | Supplementary Table S1 |
| `aadr/res/` | Per-panel hcPCA and PPCA results: PCs, eigenvalues and eigenvectors (`.npz`), heterozygosity, diagonal corrections, population F2 | Figs 5, 6 |
| `aadr/smartpca/` | smartpca eigenvalues and eigenvectors | Figs 5, 6, Supplementary Figs |
| `aadr/at2/` | Pairwise ADMIXTOOLS 2 F2 for each panel | Figs 5, 6 |
| `aadr/figdata/`, `aadr/figdata_ph/` | Figure tables for the diploid and pseudo-haploid analyses | Figs 5, 6, Supplementary Figs |
| `aadr/f3mds/` | Individual outgroup-f3 matrix (Mbuti outgroup) and its MDS | Supplementary Fig. S9 |

The final figure tables, `numbers.csv` and `seeds.csv` are in `pipeline/results/`.
