# From research/R   Rscript verification/rna/check_65m08_10.R
source("verification/rna/meth_context_checks.R")
source("65_methylation_context/call_expectations.R")
analysis <- file.path(capture4,"analysis")
ref <- function(file) read4(paste0(file,".parquet"),analysis)
checks <- list()
for (file in c("context_summary.tsv","orthogonal_contrasts.tsv","per_feature.tsv.gz","context_overlap.tsv",
               "stratified_by_information.tsv","observed_expected.tsv")) {
  old <- ref(file)
  z <- if(file=="per_feature.tsv.gz") read4("per_feature.rds") else read4(file)
  keys <- switch(file,context_summary.tsv="context",orthogonal_contrasts.tsv=c("context","cls","mark","contrast"),
          per_feature.tsv.gz=c("context","mark","row"),context_overlap.tsv=c("context","mark"),
          stratified_by_information.tsv=c("context","mark","decile"),
          observed_expected.tsv=c("mark","outcome","model","context"))
  z <- z[names(old)]
  for (kind in c("unrounded","wire")) {
    name <- paste(kind,file)
    y <- if (kind=="wire") read4(file,old4) else old
    x <- if (kind=="wire") print_fields(z,6) else z
    checks[[name]] <- compare_sheet(x,y,name,keys,signed=c("mean_pp","delta"),
      atol=if(file %in% c("context_summary.tsv","observed_expected.tsv")) 1e-9 else 1e-12,
      rtol=if(file=="observed_expected.tsv") 1e-9 else 1e-12)
  }
}
checks$share <- check4("three_context_share.tsv",print_fields(read4("three_context_share.tsv"),4),key="count")
z <- read4("cre_block.tsv")
z$pct_block <- round(z$pct_block,1)
z$pct_elsewhere <- round(z$pct_elsewhere,1)
checks$linked <- check4("v9_cre_block_lab.tsv",z,key="context")
z <- read4("lab_overlap.tsv")
for (column in names(z)[grepl("pct|callrate",names(z))]) z[[column]] <- round(z[[column]],1)
checks$overlap <- check4("v1_overlap.tsv",z,key=c("mark","context"))
z <- read4("decile_comparison.tsv")
z <- z[z$order=="original",c("decile","context","size","mean")]
names(z)[1] <- "dec"
z$mean <- round(z$mean,1)
checks$decile <- check4("v1_info_deciles_lab_mc.tsv",z,key=c("dec","context"))
expected <- read4("lab_expected.tsv")
for (spec in c("info","baseline")) {
  z <- expected[expected$spec==spec,c("context","obs","exp","ratio")]
  z$ratio <- round(z$ratio,2)
  name <- if(spec=="info") "v1_obs_exp_lab_mc_infoonly.tsv" else "v1_obs_exp_lab_mc.tsv"
  checks[[spec]] <- check4(name,z,key="context",atol=1e-9,rtol=1e-9)
}
fit <- read4("expectation_models.rds")
prior <- read_npz(file.path(analysis,"weights.npz"))
features <- read4("per_feature.rds")
lab <- read4("expectation_laboratory.rds")
z <- read4("v1_design.parquet",analysis)
wire <- read4("decile_membership.rds")
wire$dec <- wire$original
checks$assignment <- compare_sheet(wire[c("context","dec","info","mean_mod_group_1","sig_auto")],
  z[c("context","dec","info","mean_mod_group_1","sig_auto")],"BED row and decile membership")
parts <- list()
for (label in names(fit)) {
  baseline <- endsWith(label,"baseline")
  if (startsWith(label,"v1")) {
    x <- context_design(lab$linfo,if (baseline) lab$mean_mod_group_1)
    y <- as.integer(lab$sig_auto)
  } else {
    d <- features[features$mark==sub("_.*","",label),]
    x <- context_design(d$logN,if (baseline) pmin(99.5,pmax(.5,d$ctrl)))
    y <- if (grepl("lab_call",label)) d$lab_call else d$pool_call
  }
  input <- list(design=x,outcome=y,coef=fit[[label]]$beta,fitted=fit[[label]]$probability)
  for (key in names(input)) {
    name <- paste0(label,"_",key)
    parts[[name]] <- part4(name,input[[key]],prior[[name]],
       tol=switch(key,outcome=0,design=1e-12,1e-9),sign_test=key=="coef")
  }
}
source("verification/rna/meth_verifier_models.R")
parts <- c(parts,verifier_fits(read4("matched_extract_fits.rds"),"v7"))
v7 <- read4("extract_deciles.tsv")
v7$lab_pct <- round(v7$lab_pct,1)
v7$pool_pct <- round(v7$pool_pct,1)
checks$v7 <- check4("v7_matched_info_pool.tsv",v7[c("dec","n","lab","pool","context","lab_pct","pool_pct")],
                   key=c("context","dec"),atol=0,rtol=0)
save4(parts,"09_11_design")
finish4(checks,"08_11")
