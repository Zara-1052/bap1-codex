# Rscript verification/rna/check_64_figures.R after 64t2–u
source("verification/rna/atac_checks.R")
folder <- "64_atac/figures"
checks <- list()
x <- readRDS("64_atac/changes/contrast_steps.rds")
d <- read64("dispersion_steps.tsv.gz","64_atac/changes")
for (choice in c("geometric","arithmetic")) {
  original <- if (choice=="geometric") "64_atac" else "64_atac/arithmetic"
  y <- readRDS(file.path(original,"models/fullpeak/guessed.rds"))
  checks[[choice]] <- compare_sheet(x[[choice]],y$values,paste("trace",choice),atol=0,rtol=0)
  checks[[paste0(choice,"_disp")]] <- compare_sheet(data.frame(value=d[[paste0(choice,"_dispersion")]]),
    data.frame(value=y$dispersion),paste("dispersion",choice),atol=1e-12,rtol=1e-12)
}
selected <- function(z) !is.na(z$padj) & z$padj<.05
checks$fixed <- compare_sheet(data.frame(hit=selected(x$fixed_dispersion)),data.frame(hit=selected(x$geometric)),
                               "calls after changing scale only with fixed dispersions",atol=0,rtol=0)
fit <- read64("balance.tsv",folder)
expected <- subset(read64("de_summary.tsv","64_atac/arithmetic/models/bed_full"),design=="~date+genotype")
checks$fit <- compare_sheet(fit[names(expected)],expected,"direction panel A")
stopifnot(all(fit$percent==100*fit$up/fit$sig),all(fit$label==sprintf("%.1f%%",fit$percent)))
held <- read64("heldout.tsv",folder)
expected <- read64("heldout.tsv","64_atac/arithmetic/replication_bed")
checks$held <- compare_sheet(held[names(expected)],expected,"direction panel B")
stopifnot(all(held$label==sprintf("%.1f%%",100*held$same_sign_in_other_date/held$n_called)))
x <- read64("width.tsv",folder)
source <- read64("width_offsets.tsv")
source <- source[source$group!="all",]
checks$width <- compare_sheet(data.frame(n=x$n,value=x$offset),
           data.frame(n=rep(source$n,2),value=c(source$reads,source$fragments)),"count panel A")
checks$totals <- compare_sheet(read64("calls.tsv",folder)[names(read64("by_unit.tsv","64_atac/read_models/reported"))],
  subset(read64("by_unit.tsv","64_atac/read_models/reported"),regions=="all"),"count panel B")
write_checks(do.call(rbind,checks),"verification/rna/64_figures.tsv")
