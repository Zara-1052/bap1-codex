# From research/R run   Rscript verification/rna/check_19p.R
source("verification/rna/check_table.R")
ref <- "../reviews/opus_audit/astra_unreviewed"
out <- "19_long_genes/four_group"
fresh <- "10_rna/requantified/four_group"
checks <- list()
d <- read.delim(file.path(out,"four_rna_L1.tsv"))
printed <- d
for (key in c("estimate","lo","hi","df")) printed[[key]] <- sprintf("%.5f",d[[key]])
checks$ols <- compare_sheet(printed,file.path(ref,"results/four_rna_L1.tsv"),"four_rna_L1",c("set","contrast"))
checks$independent <- compare_sheet(file.path(out,"four_rna_check.tsv"),file.path(ref,"verify/results/four_rna_check.tsv"),
    "four_rna_check","contrast",atol = 1e-9,rtol = 1e-9,signed = c("adult_held","P11_P12","adult_minus_early"))
scores <- read.delim(file.path(out,"library_scores.tsv"))
genes <- read.delim(file.path(out,"gene_weights.tsv"))
diff <- read.delim(file.path(out,"weight_differences.tsv"))
designs <- readRDS(file.path(out,"designs.rds"))
record <- readLines(file.path(ref,"verify/logs/v_four_rna.log"))
gap <- as.numeric(sub("^.*: ","",record[grep("^max ",record)]))
cat("Historical file-reader gap",gap,"observed",max(abs(as.matrix(diff[grep("^historical_",names(diff))]))),"\n")
stopifnot(nrow(genes) == 760L,!anyDuplicated(genes$id10),nrow(scores) == 24L,
          all(colSums(genes[1:4]) > .99999),all(colSums(genes[1:4]) < 1.00001),
          max(abs(as.matrix(diff[grep("^historical_",names(diff))]))) == gap)
controls <- paste0("RNAseqLateCtrl",c(1,2,4))
outcomes <- c(paste0("RNAseqLateCtrl",c(3,5,6,7)),paste0("RNAseqLateMut",c(3,5,6,7)))
stopifnot(setequal(scores$public_name[scores$training_control],controls),
          setequal(scores$public_name[scores$held],outcomes),!length(intersect(controls,outcomes)))
for (design in designs) {
  meta <- scores[match(rownames(design),scores$public_name), ]
  stopifnot(all(design[,"mut"] == (meta$condition == "mut")),qr(design)$rank == ncol(design))
  for (a in unique(meta$stratum)) {
    selection <- as.numeric(meta$stratum == a)
    stopifnot(max(abs(qr.resid(qr(design[,colnames(design) != "mut",drop = FALSE]),selection))) < 1e-12)
  }
}
# An independent normalized-count sensitivity uses the same assignments and arm weights.
stopifnot(identical(designs,readRDS(file.path(fresh,"designs.rds"))),
          identical(genes,read.delim(file.path(fresh,"gene_weights.tsv"))))
new <- read.delim(file.path(fresh,"four_rna_L1.tsv"))
paired <- merge(d,new,by = c("set","contrast"),suffixes = c("_original","_requantified"))
for (key in c("estimate","lo","hi")) {
  old <- paired[[paste0(key,"_original")]]
  current <- paired[[paste0(key,"_requantified")]]
  paired[[paste0("difference_",key)]] <- current-old
  paired[[paste0("sign_change_",key)]] <- sign(current) != sign(old)
}
print(paired[paired$contrast == "discordant", ])
readr::write_tsv(paired,"verification/rna/requantified/four_rna.tsv",num_threads = 1)
write_checks(do.call(rbind,checks),"verification/rna/19p.tsv")
