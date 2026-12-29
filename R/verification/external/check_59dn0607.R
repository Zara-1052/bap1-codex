# Rscript verification/external/check_59dn0607.R
source("59_cerebellar_dnmt/matched_samples.R")
source("verification/external/cerebellar_checks.R")
checks <- list()
# Keep support, included words, total masses and thresholds exact.
# Effective size uses a floating sum and is on the scale of hundreds
# of thousands. Retain 1e-8 absolute and 1e-12 relative precision.
checks$counts <- dnmt_file("balanced_support","balance",c("method","match","screen","group","sample"),
                       "effective",1e-8,1e-12)
fields <- c("value","lo","hi","se","screen_min","screen_max")
checks$estimates <- dnmt_file("balanced_effects","balance",c("method","match","group","sample","metric"),
                      fields,1e-8,signs=setdiff(fields,"se"))
# Check every individual matching weight directly against the
# archived implementation's sufficient statistics on each omission.
designs <- readRDS(file.path(dnmt_tables,"matching_weights.rds"))
scores <- dnmt_scores()
labels <- file.path(recovery,"balance")
rows <- list()
for (kind in c("level","motif")) {
  map <- read_tsv(file.path(labels,paste0(kind,".tsv")))
  n <- read_npz(file.path(labels,paste0(kind,".npz")))$values[,,,1]
  total <- apply(n,c(1,3),sum)
  for (spec in designs) {
    if (spec$kind!=kind) next
    for (screen in age_screens) {
      i <- which(map$group %in% spec$groups & map$screen==as.integer(screen))
      stopifnot(length(i)==4L*length(spec$groups))
      for (omit in 0:19) {
        actual <- spec$screens[[screen]]$weights[[omit+1L]]
        by_cell <- total[i,]
        if (omit) by_cell <- by_cell-n[i,omit,]
        if (kind=="level") {
          expected <- apply(by_cell,2,min)
        } else {
          complement <- scores$comp+1L
          expected <- apply(pmin(by_cell,by_cell[,complement]),2,min)
          expected[seq_along(complement)>=complement] <- 0
          stopifnot(identical(actual$second,complement[actual$first]))
        }
        found <- numeric(length(expected))
        found[actual$first] <- actual$mass
        bad <- which(found!=expected)
        if (length(bad)) {print(head(bad));stop(kind," incorrect common mass")}
        rows[[length(rows)+1L]] <- data.frame(kind,match=paste(spec$groups,collapse="_vs_"),
             screen,omit,cells=length(found),positive=sum(found>0L),mass=sum(found),mismatch=length(bad))
      }
    }
  }
}
facts <- dplyr::bind_rows(rows)
write_precise(facts,"verification/external/59dn06_mass.tsv")
cat(sum(facts$cells),"exact weight cells across",nrow(facts),"repeated matches\n")
save_comparison(do.call(rbind,checks),"verification/external/59dn0607.tsv")
