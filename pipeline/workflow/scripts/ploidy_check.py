"""Stage test: how many simulated diploid individuals have no heterozygous genotype among the first 1,000 SNPs (the SNPs from which
ADMIXTOOLS 2 with adjust_pseudohaploid=TRUE infers ploidy, so that such individuals would be treated as haploid). Complete data.
usage: ploidy_check.py OUT.csv PREFIX [PREFIX ...]"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import pcalib as P
rows = []
for pre in sys.argv[2:]:
    g, lab, pos = P.read_eigenstrat(pre); nohet = ~(g[:1000] == 1).any(0)
    rows.append(dict(prefix=pre, n_individuals=g.shape[1], n_no_het_in_first_1000=int(nohet.sum())))
pd.DataFrame(rows).to_csv(sys.argv[1], index=False)
