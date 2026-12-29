# Rscript verification/external/check_57s2.R
source("verification/external/em_tests.R")
folder <- "57_em/historical/orientation"
historical <- read_tsv(file.path(folder,"word_signs.tsv"))
old <- read_npy("verification/external/iterations/58/fits/design.npy")
panel <- em_panel()$panel
code <- 1L+panel$code
given <- read_tsv(file.path(folder,"affected_dyads.tsv"))
changed <- which(sign(old[,2])!=historical$new[code])
stopifnot(identical(given$row,changed),all(sign(old[,2])==historical$old_sign[code]),
          all(panel$chrom[changed]==given$chrom),all(panel$pos0[changed]==given$pos0),
          all(abs(old[changed,2])<1e-12),all(historical$word[code[changed]]==historical$reverse[code[changed]]))
cat("First change in the original orientation\n")
print(given[1,])
print(historical[code[changed[1]],])
# All estimates other than the two orientation-dependent columns, and
# every continuous and strong score endpoint, should be unchanged.
stopifnot(!any(abs(old[changed,2])>=1))
current <- readRDS(file.path(em_tables,"balance_omissions.rds"))
prior <- readRDS(file.path(folder,"balance_omissions.rds"))
checks <- list()
for (screen in names(current)) {
  for (name in names(current[[screen]])) {
    a <- current[[screen]][[name]]
    b <- prior[[screen]][[name]]
    unaffected <- setdiff(colnames(a),c("favored_D","unfavored_D"))
    stopifnot(identical(a[,unaffected],b[,unaffected]))
    # At a tie both responses use half the two-side sum. Splitting the
    # probability equally preserves the amount on the two sides together.
    err <- abs((a[,"favored_D"]+a[,"unfavored_D"])-(b[,"favored_D"]+b[,"unfavored_D"]))
    stopifnot(max(err)<1e-9)
    checks[[paste(screen,name)]] <- data.frame(screen,name,unchanged=length(a[,unaffected]),
           sum_error=max(err),change=max(abs(a-b)))
  }
}
effects <- read_tsv(file.path(em_tables,"orientation_changes.tsv"))
print(table(effects$sign_change,effects$interval_change))
stopifnot(nrow(effects)==204L,all(!effects$sign_change),all(!effects$interval_change))
write_precise(do.call(rbind,checks),"verification/external/57s2.tsv")
cat("Maximum estimate change",max(abs(effects$delta)),"and interval endpoint change",
    max(abs(effects$lo-effects$old_lo),abs(effects$hi-effects$old_hi)),"points\n")
