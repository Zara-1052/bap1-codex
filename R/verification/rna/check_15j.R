# From research/R run   Rscript verification/rna/check_15j.R
source("verification/rna/check_table.R")
out <- "15_cell_identity/tables"
ref <- "../investigations/cell_identity/results"
files <- c("cg_local.tsv.gz","cg_local_effects.tsv","cg_local_samples.tsv","cg_interactions.tsv",
           "cg_wgbs.tsv","ring_neighbors.tsv","ring_libraries.tsv")
checks <- lapply(files,function(file) {
  x <- read_check(file.path(out,file))
  y <- read_check(file.path(ref,file))
  if (file == "cg_wgbs.tsv") {
    cols <- c("region","ctrl","mut","delta_evoC")
    pilot <- compare_sheet(x[cols],y[cols],file,atol = 2e-5,rtol = 0,signed = "delta_evoC")
    x$delta_evoC <- y$delta_evoC <- NULL
  } else pilot <- NULL
  rbind(pilot,compare_sheet(x,y,file,atol = 1e-12,rtol = 5.01e-10,
                exact = c("start","end","rank","nref","ncg","shared","peers","at_least_as_low"),
                signed = c("delta","delta_bs"),hits = c("p","p_perm")))
})
write_checks(do.call(rbind,checks),"verification/rna/15j.tsv")
x <- subset(read.delim(file.path(out,"cg_local_effects.tsv")),region %in% c("promoter","body"))
y <- subset(read.delim(file.path(out,"locus_effects.tsv")),
            scale == "percentage_points" & region %in% c("promoter","body"))
k <- merge(x,y,by = c("region","mark","stage"))
stopifnot(nrow(k) == 12L,all(abs(k$delta.x - k$delta.y) < .0001))
cat("Direct CpG vs interval estimates, maximum difference in percentage points",max(abs(k$delta.x-k$delta.y)),"\n")
