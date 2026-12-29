# Rscript verification/external/check_88m0509.R
source("verification/external/mature_compare.R")
draws <- load_mature("chromosome_draws")
raw <- read_npy(file.path(audit,"draws.npy"))
stopifnot(identical(dim(draws),dim(raw)))
checks <- list()
checks$draws <- compare_tables(data.frame(n=c(draws)),data.frame(n=c(raw)),"multinomial draws")
empty <- read_mature("empty_groups")
old_sums <- read_tsv(file.path(prior,"cg_sums.tsv.gz"))
ring <- subset(old_sums,panel=="ring" & support=="c12_depth5" & band=="core")
missing <- do.call(rbind,lapply(split(ring,paste(ring$assignment,ring$arm)),function(x) {
  miss <- which(drop(raw%*%x$weight[order(x$chrom)])==0)-1L
  if (length(miss)) data.frame(x[rep(1,length(miss)),names(empty)[1:5]],draw=miss)
}))
checks$empty <- compare_tables(empty,missing,"empty arms",c("assignment","arm","draw"))
for (code in c("cg","cac")) {
  k <- c("code","support","panel","assignment","arm")
  tag <- c("code","support","panel","arm","band")
  key <- list(levels=c(k,"band"),support=k,sums=c(k,"band","chrom"),
      profiles=c(tag,"profile"),assignments=c(tag,"ref","assignment"),bounds=c(tag,"ref","metric"))
  for (part in names(key)) {
    name <- paste(code,part,sep="_")
    checks[[name]] <- measure_test(name,key[[part]])
  }
  # Recheck 18 estimates from 81h and the original discordance table.
  levels <- read_mature(paste0(code,"_levels"))
  z <- levels[levels$support=="lab",]
  result <- aggregate(z$adult_M-z$adult_C,z[c("panel","arm","band")],mean)
  earlier <- read_tsv("81_joint_sites/tables/matched_summary.tsv")
  field <- if (code=="cg") "adult_T" else "CAC"
  ref <- earlier[earlier$mask=="windows" & earlier$zone %in% names(bands),c("comparison","group","zone",field)]
  names(ref) <- names(result)
  checks[[paste0(code,"_81h")]] <- compare_tables(result,ref,paste(code,"81h"),
                                      c("panel","arm","band"),"x",1e-5)
}
terms <- c("code","support","panel","young","mature","arm","band")
checks$age <- measure_test("age_effects",terms)
checks$calibration <- measure_test("younger_predictions",c(terms,"fit","metric"))
base <- c("support","arm","band")
checks$observed <- measure_test("age_assignments",c(base,"assignment","age"))
checks$pools <- measure_test("age_pools",c(base,"age","pool"))
checks$interaction <- measure_test("interaction",c(base,"metric"))
cat(nrow(draws)-1,"chromosome draws and",nrow(empty),"missing arm by assignment cells verified\n")
save_comparison(do.call(rbind,checks),"verification/external/88m0509.tsv")
