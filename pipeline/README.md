# Pipeline: PCA and F-statistics (Popli & Peter, GENETICS revision)

One Snakemake workflow that regenerates every figure, table and quoted number of `paper/main.tex` and `paper/supplement.tex`.

```
cd clean/pipeline && source env.sh                       # pca-revision conda env + R library (slendr, admixtools)
snakemake -s workflow/Snakefile -n                        # dry run (config/config.yaml)
snakemake -s workflow/Snakefile --profile profiles/local  # full run, 12 cores (simulations about 3 h; Human Origins about 1 h)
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
| Supp Fig S2 | figS2 | figS2_f4_missing_tests |
| Supp Fig S3 | figS_graphs_by_pulse | figS3_graphs_by_pulse |
| Supp Figs S4-S6, S8 | aadr_figure | figS4_aadr_modern_pcs, figS5_aadr_world, figS6_aadr_ancient_pcs, figS8_aadr_ancient_biplots |
| Supp Fig S7 | aadr_pseudohaploid_panel, aadr_figdata_pseudohaploid, aadr_pseudohaploid_compare, figS_aadr_pseudohaploid | figS7_aadr_ancient_pseudohaploid (+ tables/aadr_pseudohaploid_comparison.csv) |
| Supp Fig S9 | aadr_f3_mds, figS_ancient_f3_mds | figS9_ancient_f3_mds |
| Supp Table S1 | table_ancient_groups | tables/tableS_ancient_groups.{csv,tex} |
| Quoted numbers | numbers | numbers.csv |

Plot-time sign conventions for the Human Origins biplots: `resources/aadr/plot_signs.csv`. `paper/figures` holds copies of these outputs (renamed fig1_overview.png for Fig 1).
