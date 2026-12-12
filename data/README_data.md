# AADR v66.p1 Human Origins release

The real-data analyses use the Human Origins release of the Allen Ancient DNA Resource (AADR), version 66.p1:
Mallick S, Micco A, Mah M, et al. (2024) The Allen Ancient DNA Resource (AADR) a curated compendium of ancient human genomes. Scientific Data 11:182. https://doi.org/10.1038/s41597-024-03031-7
Data: Harvard Dataverse, doi:10.7910/DVN/FFIDCW, version 14 (licence CC0 1.0). https://doi.org/10.7910/DVN/FFIDCW

Files used (put them in one directory and set `aadr.input_dir` in pipeline/config/config.yaml):

| File | Size (bytes) | MD5 |
|---|---|---|
| v66.p1_HO.geno | 4,029,634,650 | 9f9f0629f803835985bc38856e989995 |
| HO.snp | 36,800,253 | fbd2cfe09ec6bad794f7607768b57a3a |
| HO.ind | 1,176,253 | a14985ffae6dd33a00f4fd5bfefe58c5 |
| HO.anno | 15,465,906 | 548b011b4adbcd46f0ff66b957c59c3f |

(`aadr_v66p1_HO.md5` holds the same checksums for `md5sum -c`. The Dataverse file names may carry a version prefix; rename the .ind, .snp and .anno files to HO.ind, HO.snp and HO.anno.)

The pipeline builds three panels from these files (rule `aadr_panels`, script `build_panels_v66.py`); their membership is in `intermediate/aadr_v66p1/panel_definitions/` (`*.ind`, `*.panel_table.csv`, `summary_*.csv`) so the panels can be checked without rerunning.
