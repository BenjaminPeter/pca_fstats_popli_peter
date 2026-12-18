# Pipeline: PCA and F-statistics (Popli & Peter, GENETICS revision)

One Snakemake workflow that regenerates every figure, table and quoted number of `paper/main.tex` and `paper/supplement.tex`.

```
cd clean/pipeline && source env.sh                       # pca-revision conda env + R library (slendr, admixtools)
snakemake -s workflow/Snakefile -n                        # dry run (config/config.yaml)
snakemake -s workflow/Snakefile --profile profiles/local  # full run, 12 cores
snakemake -s workflow/Snakefile --profile profiles/local --configfile config/smoke.yaml   # pipeline test (minutes)
```
Outputs: `clean/res/final/` (figures/, tables/, numbers.csv, seeds.csv). Intermediate files: `clean/res/pipeline_work/`.
Stages (workflow/rules): simulate, estimate, test, aadr, figures, numbers. Every random draw is seeded from `global_seed` (seeds.csv).
Human Origins input: AADR v66.p1 HO release (`config aadr.input_dir`), not redistributable.

| Paper item | Rule | Output in res/final/figures |
|---|---|---|
| Fig 1 | fig1 | fig1_framework |
| Fig 2 | fig2 | fig2_example_graph |
| Fig 3 | fig3 | fig3_f2_vs_pcs |
| Fig 4 | fig4 | fig4_random_graphs |
| Fig 5, Fig 6 | aadr_figure | fig5_aadr_modern, fig6_aadr_ancient |
| Supp Fig S1 | figS1 | figS1_pcs_methods |
| Supp Figs S2 and S10 | est_missing_f4, quartet_coverage, compare_coverage, figS2 | figS2_f4_missing_tests, figS10_missingness |
| Supp Fig S3 | figS_graphs_by_pulse | figS3_graphs_by_pulse |
| Supp Figs S4-S6, S8 | aadr_figure | figS4_aadr_modern_pcs, figS5_aadr_world, figS6_aadr_ancient_pcs, figS8_aadr_ancient_biplots |
| Supp Fig S7 | aadr_pseudohaploid_panel, aadr_figdata_pseudohaploid, aadr_pseudohaploid_compare, figS_aadr_pseudohaploid | figS7_aadr_ancient_pseudohaploid (+ tables/aadr_pseudohaploid_comparison.csv) |
| Supp Fig S9 | aadr_f3_mds, figS_ancient_f3_mds | figS9_ancient_f3_mds |
| Supp Table S1 | table_populations | tables/tableS1_populations.{csv,tex} |
| Quoted numbers | numbers | numbers.csv |

Plot-time sign conventions for the Human Origins biplots: `resources/aadr/plot_signs.csv`. `paper/figures` holds copies of these outputs (renamed fig1_overview.png for Fig 1).

### Missing data in Figs. 3, S2 and S10 and the Human Origins panels

Missing-data PPCA uses a separate EM fit at each displayed rank. At full rank, the initial centered matrix is reconstructed exactly. Figs. 3 and S2 retain pairwise-complete PPCA and hcPCA for comparison with EM. Both scenarios use the same 300 underlying replicates. Scenario A masks half of all genotype cells without replacement. In scenario B each individual has an independent missing probability drawn uniformly between 0 and 0.9.

The EM always uses the PPCA model. Its predictions give the corrected covariance (mean of predicted products over all SNPs plus the observed-site-corrected mean of observed minus predicted products). PPCA-EM fits PPCA to this matrix; hcPCA-EM subtracts the observed-site heterozygosity term diag(h/o) and keeps the leading components, so the heterozygosity correction is applied only once. hcPCA-EM is not defined at full rank. Run `python workflow/scripts/test_em.py` for small numerical checks of `pcalib.em_impute`.

Fig. S2G uses the count of SNPs observed in all four individuals. Fig. S10 compares this with shared fraction, maximum, mean and individual missingness. The `figS2_coverage_correlations.csv` table reports signed Spearman correlations with absolute error. For the individual metric the four rows within a replicate have the same error. These correlations are descriptive. The other measures use one row per quartet.

### Rebuilding Fig. S2

For each pair, average the final EM-predicted products over all sites and add the mean of observed minus predicted products at jointly observed sites. Double-center this matrix before fitting PPCA. The jackknife holds predictions fixed and recomputes both averages for the retained blocks. The full configuration uses nine PCs and 30 iterations. The method key `f_EM_PPCA9_PPCA_9` denotes this corrected estimator. For a targeted rebuild, run the following from the pipeline directory with the same configuration as the original run.

```sh
snakemake -s workflow/Snakefile --cores 4 figS2 numbers
```

### Scope of the default workflow

The default target builds six main figures and ten supplementary figures, the ancient-groups table, summary numbers, seeds and the complete-data equality check. The quartet-only comparison and ploidy diagnostics remain available as optional checks. The random-graph sweep covers the 20 PC counts shown in Figs. 4 and S3. The legacy filename `fig2_panelD_rmse_ci.csv` contains the displayed means and bootstrap intervals. The `v66_fst_*` filenames are retained for compatibility and now contain variance summaries without FST estimates.
