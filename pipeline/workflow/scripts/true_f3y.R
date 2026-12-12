# Stage: truth for F3(X8; X2, X3) (Fig 2D). Generated from simulate_slendr.R: identical model construction, truth run only (seed + 4).
# Stage: simulate. Final slendr/msprime 10-population model (Ne, split scale sp, migration proportion mu, nind per pop).
# Ported from code/Snakemake_pipelines/simulations/slendr_sim.R. Change vs original: random seed is taken from
# snakemake@params$seed (global seed scheme in Snakefile, config: global_seed) instead of the run id wildcard.
# NOTE: wildcard "mu" is the F4 admixture (migration) proportion, not a mutation rate.
library(dplyr)
library(ggplot2)
library(magrittr)

# load slendr itself
library(slendr)
# REVISION ADDITION: use the ephemeral uv-managed Python environment so this
# script works when invoked as a fresh Rscript process by Snakemake (the
# original init_env() only looks for a pre-activated conda/virtualenv).
init_env(uv = TRUE)

sim_func <- function(sp, Ne, gentime, st_array, mgen_array, madm_array, mgen, mprop,
                     mutation_rate, recombination_rate, slength, s1,
                     genfile, outfile, outf2, seed=NULL){
  # REVISION ADDITION: the original script had no RNG seed (msprime draws were
  # unseeded), so runs were not exactly reproducible. We thread a seed through
  # from the Snakemake run ID (see rule slendrSimulate) to define a fixed,
  # reproducible baseline for the resubmission, per the accepted plan.
  if (is.null(seed)) seed <- 1
  seed <- as.integer(seed)

  mutation_rate=as.numeric(mutation_rate)
  recombination_rate=as.numeric(recombination_rate)
  slength=as.numeric(slength)

  mprop=as.numeric(mprop)
  s1=as.integer(as.integer(s1)/10)
  Ne=as.integer(Ne)
  sp=as.integer(sp)
  mgen=mgen*sp*gentime    #gentime is multiplied bcoz slendr works with yrs. and not generation


  mgen_array=mgen_array*sp*gentime
  mgenF = mgen_array[1]
  mgenG = mgen_array[2]
  mgenH = mgen_array[3]
  mgenI = mgen_array[4]
  mgenJ = mgen_array[5]


  madmF = madm_array[1]
  madmG = madm_array[2]
  madmH = madm_array[3]
  madmI = madm_array[4]
  madmJ = madm_array[5]

  st_array=st_array*sp*gentime
  st01 = st_array[1]
  st02 = st_array[2]
  st03 = st_array[3]
  st04 = st_array[4]



  n1anc = gentime
  n2anc = gentime
  n3anc = gentime
  n4anc = gentime

  #creating first 5 pops
  pop5 <- population("pop5", N = Ne, time = st04+1)
  pop1 <- population("pop1", N = Ne, time = st04, parent = pop5)
  pop4 <- population("pop4", N = Ne, time = st03, parent = pop1)
  pop3 <- population("pop3", N = Ne, time = st02, parent = pop4)
  pop2 <- population("pop2", N = Ne, time = st01, parent = pop1)

  #admixing first five populations to get five admixed populations

  pop6 <- population("pop6", N = Ne, time = mgenF, parent = pop4)
  pop7 <- population("pop7", N = Ne, time = mgenG, parent = pop3)
  pop8 <- population("pop8", N = Ne, time = mgenH, parent = pop2)
  pop9 <- population("pop9", N = Ne, time = mgenI, parent = pop1)
  pop10 <- population("pop10", N = Ne, time = mgenJ, parent = pop1)

  gf <- list(
    gene_flow(from = pop5, to = pop6, start = mgenF-gentime, end = mgenF-(2*gentime), rate = 1-madmF),
    gene_flow(from = pop4, to = pop7, start = mgenG-gentime, end = mgenG-(2*gentime), rate = 1-madmG),
    gene_flow(from = pop3, to = pop8, start = mgenH-gentime, end = mgenH-(2*gentime), rate = 1-madmH),
    gene_flow(from = pop4, to = pop9, start = mgenI-gentime, end = mgenI-(2*gentime), rate = 1-madmI),
    gene_flow(from = pop2, to = pop10, start = mgenJ-gentime, end = mgenJ-(2*gentime), rate = 1-madmJ),

    gene_flow(from = pop3, to = pop2, start = mgen, end = mgen-gentime, rate = mprop)
  )

  model <- compile_model(
    populations = list(pop5,pop1,pop4,pop3,pop2,pop6,pop7,pop8,pop9,pop10),
    generation_time = gentime,
    direction = "backward",
    gene_flow = gf


  )

  #plot_model(model)

  # Truth for F3(X8; X2, X3): the admixed population X8 (pop3 / pop2 mixture) against its sources. Same model as simulate_slendr.R,
  # separate seeded msprime run (seed + 4); no genotypes are generated.
  v8 <- schedule_sampling(model, times = n1anc, list(pop8, 5000))
  v2 <- schedule_sampling(model, times = n1anc, list(pop2, 5000))
  v3 <- schedule_sampling(model, times = n1anc, list(pop3, 5000))
  ts_y <- msprime(model, samples = rbind(v8, v2, v3), sequence_length = slength, recombination_rate = recombination_rate, random_seed = seed + 4L)
  s_y <- ts_samples(ts_y) %>% split(., .$pop) %>% lapply(pull, "name")
  f3_8_23 = ts_f3(ts_y, A=s_y$pop8, B=s_y$pop2, C=s_y$pop3, mode = "branch")$f3
  write.table(f3_8_23, file = outfile, row.names=FALSE, col.names=FALSE, sep=',')
}

sim_func(sp=snakemake@wildcards[["sp"]], Ne=snakemake@params[["Ne"]], gentime= snakemake@params[["gentime"]],
  st_array=snakemake@params[["st_array"]],
  mgen_array=snakemake@params[["mgen_array"]], madm_array=snakemake@params[["madm_array"]],
  mgen=snakemake@params[["mgen"]], mprop=snakemake@wildcards[["mu"]],
  mutation_rate=snakemake@params[["mutation_rate"]], recombination_rate=snakemake@params[["recombination_rate"]],
  slength=snakemake@params[["length"]],
  s1=snakemake@params[["nind"]], genfile=NULL,
  outf2=NULL, outfile=snakemake@output[["outfile"]],
  seed=snakemake@params[["seed"]])

