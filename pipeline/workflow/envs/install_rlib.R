# R packages that are not on conda: slendr 1.6.0 (CRAN), admixtools 2.0.10 (GitHub tag), admixr, readr 2.1.5 (pinned: admixtools 2.0.10 still calls
# readr::read_table2, removed in readr >= 2.2). Installed into a private library (conda's R library is read-only):
#   mkdir -p rlib && export R_LIBS_USER=$PWD/rlib && Rscript envs/install_rlib.R
# slendr additionally needs its Python backend once:  Rscript -e 'library(slendr); init_env(uv = TRUE)'   (workflow scripts call init_env(uv = TRUE))
lib <- Sys.getenv("R_LIBS_USER"); stopifnot(nzchar(lib)); dir.create(lib, showWarnings = FALSE, recursive = TRUE)
options(repos = c(CRAN = "https://cloud.r-project.org")); Sys.setenv(CXX11STD = "-std=gnu++17")   # RcppArmadillo needs C++14+
install.packages("remotes"); remotes::install_version("readr", "2.1.5", lib = lib, upgrade = "never")
remotes::install_version("slendr", "1.6.0", lib = lib, upgrade = "never")
remotes::install_github("uqrmaie1/admixtools@v2.0.10", lib = lib, upgrade = "never", dependencies = TRUE)
install.packages("admixr", lib = lib)
stopifnot(as.character(packageVersion("slendr")) == "1.6.0", as.character(packageVersion("admixtools")) == "2.0.10")
