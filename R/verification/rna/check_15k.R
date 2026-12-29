# From research/R run   Rscript verification/rna/check_15k.R
source("verification/rna/check_table.R")
out <- "15_cell_identity/tables"
ref <- "../investigations/cell_identity/results"
files <- c("site_membership.tsv.gz","site_normal.tsv.gz","site_effects.tsv","site_libraries.tsv.gz")
checks <- lapply(files,function(file) {
  compare_sheet(file.path(out,file),file.path(ref,file),file,atol = 1e-12,rtol = 5.01e-10,
                exact = c("peak","center","order","panel"),signed = "delta",hits = c("p","p_perm"))
})
write_checks(do.call(rbind,checks),"verification/rna/15k.tsv")
x <- subset(read.delim(file.path(out,"site_effects.tsv")),panel == "UBC_diff" & scale == "all_distal")
prior <- read.delim("../investigations/lineage/results/chromatin_effects.tsv.gz")
y <- subset(prior,subset == "primary" & method == "ratio" & numerator == "UBC_diff" & denominator == "all_distal")
joined <- merge(x,y,by.x = c("mark","stage"),by.y = c("mark","age"))
stopifnot(nrow(joined) == 7L,max(abs(joined$delta.x-joined$delta.y)) < 1e-6)
cat("Seven earlier UBC contrasts recovered\n")
# Confirm the connected 42a–d pass against the earlier run from supplied
# lineage binaries. Compare the actual files, including membership order.
comparison <- data.frame(file = files,
  connected = vapply(file.path(out,files),function(p) digest::digest(file = p,algo = "sha256"),character(1)),
  supplied = vapply(file.path("verification/rna/iterations/15k_supplied",files),
                    function(p) digest::digest(file = p,algo = "sha256"),character(1)))
stopifnot(all(comparison$connected == comparison$supplied))
write.table(comparison,"verification/rna/15k_connected.tsv",sep = "\t",row.names = FALSE,quote = FALSE)
cat(nrow(comparison),"outputs unchanged with fresh chapter 42 inputs\n")
