# Rscript verification/contacts/check_89a.R from research/R
# Discrete assignments exact throughout. Allow 3e-12 relative error for the
# published 13 and 12 digit sums plus distinct accumulation orders. Allow
# at most 1e-10 points near zero. The 10 digit 45j release allows 6e-10
# relative at nonzero effects. Inspect the pre-export sums independently.
source("verification/contacts/compare.R")
source("45_acquisition/trajectories.R")
path <- "89_kinetics/tables"
native <- "verification/contacts/iterations/89/first"
reference <- "../investigations/kinetics/results"
files <- function(folder,name) fread(file.path(folder,name),na.strings="NA")
pools <- files("45_acquisition/tables","libraries.tsv")
counts <- files(path,"window_counts.tsv.gz")
members <- readRDS(file.path(path,"members.rds"))
check <- list(check_columns(pools,files("../investigations/acquisition/results","libraries.tsv"),
                            "all pools","offset"))

# Little-endian signed 64 bit start vector, including zero-length vectors.
# mm10 coordinates are nonnegative and fit in 31 bits.
fingerprint <- function(chrom,early,late,direction,selection,n) {
  x <- members[[chrom]][[paste0(early,late)]][[direction]][[selection]]
  stopifnot(!is.null(x),length(x)==n,all(diff(x)>0),all(x>=0),all(x %% 500L==0))
  raw <- writeBin(as.integer(rbind(x,integer(n))),raw(),size=4L,endian="little")
  digest::digest(raw,algo="sha256",serialize=FALSE)
}
counts[,sha256:=mapply(fingerprint,chrom,early,late,direction,selection,n)]
write_precise(counts,"verification/contacts/89a_window_sets.tsv.gz")
keys <- c("chrom","early","late","direction")
check$main <- check_columns(counts[selection=="at_least_20"][,dtype:="indices"],
  files(reference,"selection_checks.tsv"),"saved main starts",keys)
check$sets <- check_columns(counts,files(native,"all_selections.tsv"),"all starts",c(keys,"selection"))
stages <- c("composition_chrom.tsv.gz","composition_pools.tsv")
for(name in stages) {
  columns <- if (name==stages[1]) c(keys,"selection","offset") else c(keys[-1],"offset")
  for(folder in c(native,reference)) {
    check[[length(check)+1]] <- check_columns(files(path,name),files(folder,name),
      paste(basename(folder),name),columns,tolerance=1e-10,relative=3e-12,
      exact=c("n","blocks","dyads"))
  }
}

# The original script also checked the main age and genotype changes
# against reach_splits from the separate calculation in chapter 45.
z <- files(path,stages[2])
recovered <- z[, {
  chosen <- age_roles(early,late,pools)$test - 1L
  stage <- function(field) rowMeans(matrix(field[match(t(chosen),offset)],ncol=2L,byrow=TRUE))
  t <- stage(total)
  diff_adult <- function(x) x[4]-x[3]
  list(n=unique(n),mc_adult=diff_adult(stage(mc)),hmc_adult=diff_adult(stage(hmc)),
       total_adult=diff_adult(t),total_normal=t[3]-t[1])
},by=.(early,late,group=paste0(direction,"20"))]
for (folder in c("45_acquisition/tables","../investigations/acquisition/results")) {
  ref <- files(folder,"reach_splits.tsv.gz")[model=="main" & signal=="all" & group %in% c("gain20","loss20")]
  check[[length(check)+1]] <- check_columns(recovered,ref,paste("reach",folder),c("early","late","group"),
    fields=names(recovered),tolerance=1e-10,relative=6e-10,exact="n")
}
write_comparisons(check,"89a.tsv")
