# Rscript verification/external/check_57x13.R
source("verification/external/em_review.R")
depth <- read_tsv(file.path(review_folder,"recount_depth.tsv"))
prior <- read_tsv("../investigations/em_strands/results/export.tsv")
checks <- list(compare_tables(depth,prior[names(depth)],"independent binary count read",c("sample","strand")))
d <- read_tsv(file.path(review_folder,"direct_checks.tsv"))
# The two direct product checks and alternative exposure calculation
# use the source's 1e-8 criterion. Test every identity and site count.
for (name in c("local","latent","hazard")) {
  x <- read_tsv(file.path(review_folder,paste0(name,"_screens.tsv.gz")))
  z <- switch(name,local=subset(x,group=="gain" & orientation=="other_sex" & minimum==3 & separation=="all"),
             latent=subset(x,group=="gain" & method=="same" & minimum==3),
             hazard=subset(x,group=="gain" & orientation=="strong_A" & draws==8 & support=="pair"))
  use <- intersect(names(d),names(z))
  if (name=="latent") use <- setdiff(use,"sites")
  stopifnot(nrow(z)==8L)
  checks[[name]] <- compare_tables(d[use],z[use],name,c("pair","screen"),
             c("residual","covariance_floor_pp2","fraction_floor","log2_cross")[
               c("residual","covariance_floor_pp2","fraction_floor","log2_cross") %in% use],1e-8)
}
checks$dispersion <- em_test("dispersion","audit",c("group","batch","screen","genotype","contrast"),
               1e-9,0,"sites","residual")
save_comparison(do.call(rbind,checks),"verification/external/57x13.tsv")
