# Rscript verification/external/check_43ab.R
# Source 03 FDR table includes pandas decimal parsing differences. Distinguish
# these from positions, all selected rows and single precision signal decisions.
source("verification/core/compare.R")
source("shared/formats.R")
folder <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/specificity")
x <- readRDS("43_specificity/tables/features.rds")
ref <- read_parquet(file.path(folder,"features.parquet"))
# Signal control, response, coverage and DNA fields must agree exactly.
# Double-precision means, natural logarithms and 03 decimal columns permit
# a few ulps plus the documented absolute 1e-16 release parsing residual.
continuous <- c("Fold","FDR","Conc_ctrl","Conc_mut","log_width","log_distance","cpg_core","cpg_flank",
                "sites_core","sites_flank",grep("_rank$|_PC_",names(x),value=TRUE))
ev <- list(features=compare_tables(x,ref,"features","row",continuous,atol=1e-16,rtol=1e-14))
dna <- readRDS("43_specificity/tables/dna.rds")
old <- read_npz(file.path(folder,"dna.npz"))
stopifnot(all(dna$row == old$row),all(dna$row==x$row))
for (i in 1:2) for (j in 1:2) {
  v <- dna$percent[[i]][[j]]
  tag <- paste(c("core","flank")[i],c("mc","hmc")[j],sep="_")
  b <- old$value[,i,,j]
  colnames(b) <- colnames(v)
  ev[[tag]] <- compare_tables(as.data.frame(v),as.data.frame(b),tag)
}
save_comparison(do.call(rbind,ev),"verification/external/43ab.tsv")
