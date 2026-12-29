# From research/R in R_env after replay_64_models.R and 64l–m
# Rscript verification/rna/check_64_read_models.R
source("verification/rna/atac_model_checks.R")
out <- "64_atac/read_models/reported"
checks <- list()
check_display <- function(name,old,rounded) {
  x <- read64(paste0(name,".tsv"),out)
  y <- read64(paste0(old,".tsv"),verify64)
  for (field in rounded) x[[field]] <- round(x[[field]],4L)
  compare_sheet(x[names(y)],y,name,atol=0,rtol=0)
}
checks$unit <- check_display("by_unit","v13_de_asrun",c("up_share","reads_over_frags"))
checks$fitted <- check_display("fitted_calls","v8_de_fitted",c("up_share","r_padj_log10"))
checks$summary <- check_display("v6_de_summary","v6_de_summary",c("up_share","median_lfc","big_up_share"))
checks$held <- check_display("v6_heldout_dates","v6_heldout_dates","same_sign")
x <- read64("v6_deseq2_reads_all.tsv.gz",out)
y <- read64("v6_deseq2_reads_all.tsv.gz",verify64)
stopifnot(identical(x$rid,y$rid))
checks$read <- compare_sheet(x,y,"v6 reads",atol=0,rtol=1e-8,signed="lfc")
v13 <- read64("v13_de_asrun.tsv",verify64)
unit <- with(v13,paste(libsize,counts,regions,sep="_"))
v8 <- read64("v8_de_fitted.tsv",verify64)
fitted <- with(v8,paste(scale,counts,"all",sep="_"))
v6 <- c("idxstats_mapped_reads_all","idxstats_mapped_frags_all",
        "idxstats_mapped_reads_autosomal","idxstats_mapped_frags_autosomal",
        "quasi_1_1","quasi_1_2","quasi_2_1","quasi_2_2","quasi_3_1","quasi_3_2",
        "validation_250310_library size","validation_250310_TMM",
        "validation_250731_library size","validation_250731_TMM")
v17 <- paste("as_run_guess",rep(c("frags","twice","reads"),each=2),c("autosomal","all"),sep="_")
runs <- list(v13_de_asrun=unit,v8_de_fitted=fitted,v6_de=v6,v17_doubled=v17)
for (program in names(runs)) for (i in seq_along(runs[[program]])) {
  file <- file.path(out,paste0(runs[[program]][i],".rds"))
  checks[[paste(program,i)]] <- model_evidence(file,program,i)
}
doubled <- read64("doubling.tsv",out)
doubled <- doubled[match(v17,paste("as_run_guess",doubled$unit,doubled$area,sep="_")),]
log <- trimws(readLines(file.path(study64,"verify/logs/v17_doubled.log")))
ratios <- read64("reads_per_pair.tsv",out)
lines <- c(paste("per-library total reads / total fragments:",paste(round(ratios$reads_per_pair,3L),collapse=" ")),
  sprintf("%-13s autosomal: %d calls; all regions: %d calls",c("fragments","fragments x2","reads"),
          doubled$sig[c(1,3,5)],doubled$sig[c(2,4,6)]))
checks$doubled <- compare_sheet(data.frame(line=lines),data.frame(line=grep("per-library|autosomal:",log,value=TRUE)),"v17")
offsets <- read64("fitted_scale.tsv",out)
expected <- grep("per library:",readLines(file.path(study64,"verify/logs/v8_de_fitted.log")),value=TRUE)
lines <- vapply(unique(offsets$scale),function(s) {
  z <- offsets[offsets$scale==s,]
  sprintf("  %-16s %+.3f   per library: %s",s,z$mut_minus_ctrl[1L],paste(sprintf("%+.2f",z$log2_size),collapse=" "))
},character(1))
checks$log <- compare_sheet(data.frame(line=lines),data.frame(line=expected),"v8 effective size factors")
write_checks(do.call(rbind,checks),"verification/rna/64_read_models.tsv")
