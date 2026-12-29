# From research/R after replay_67_units.py   Rscript verification/rna/check_67k_units.R
source("verification/rna/snp_checks.R")
replay <- "verification/rna/iterations/67_units"
observed <- read67("ase_alignment_sites.tsv")
old <- read67("ase_rna_observations.tsv")
counts <- aggregate(alt~lib+pos0,observed,sum)
counts$reads <- aggregate(alt~lib+pos0,observed,length)$alt
counts$rna_alt <- counts$alt
counts$rna_ref <- counts$reads-counts$alt
fields <- c("lib","pos0","rna_ref","rna_alt")
checks <- list()
checks$depth <- compare_sheet(counts[fields],subset(old,rna_ref+rna_alt>0)[fields],
                             "site evidence",key=c("lib","pos0"))
events <- read67("events.tsv",replay)
checks$ids <- compare_sheet(observed,events,"RNA alignments",key=c("lib","alignment","pos0"),atol=0,rtol=0)
current <- read67("ase_unit_tests.tsv")
tests <- read67("tests.tsv",replay)
checks$tests <- compare_sheet(current[names(tests)],tests,"unit sensitivities",
  key=c("start_mb","unit","n","gene"),atol=1e-10,rtol=1e-10,hits=c("p","q"))
ranges <- read67("ase_mask_bounds.tsv")
reference <- subset(ranges,masked_ref_lost==0)
j <- match(paste(ranges$start_mb,ranges$gene),paste(reference$start_mb,reference$gene))
stopifnot(all(ranges$nominal==reference$nominal[j]),all(ranges$q>=.05),all(tests$q>=.05))
print(subset(read67("ase_unit_ranges.tsv"),gene %in% c("Dctd","Rwdd4a")))
print(range(ranges$p-reference$p[j]))
write_checks(do.call(rbind,checks),"verification/rna/67k_units.tsv")
