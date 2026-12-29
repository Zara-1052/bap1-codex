# 16_external_rna/section_16p2_split_libraries.R
# How similar are response estimates in disjoint groups of external libraries?
# Unit    A split of each treatment arm, then one gene measured on both sides
# Inputs  16k edgeR fits and 16o saved library assignments
# Outputs 16_external_rna/stages/*/full_*_split_reliability.tsv
# From research/R in mariner_env run   Rscript 16_external_rna/section_16p2_split_libraries.R

suppressPackageStartupMessages({library(dplyr);library(edgeR)})
source("shared/formats.R")
out <- "16_external_rna/stages"
models <- "16_external_rna/models"
tests <- data.frame(stage = c(rep("fans_confirmed",3),"TRAP_KD"),
                    measure = c("exon","body","introns","exon"))
pd <- reticulate::import("pandas",convert = FALSE)
io <- reticulate::import("io",convert = FALSE)

# 16p2.1  Retain each complete fit's normalization
# Ranks can depend on the last decimal digit in a near tie. Recreate the
# original write.table/read_table boundary for this agreement test directly
# from the R fit. Unrounded logCPM is still present in 16k.
import_cpm <- function(measure,panel) {
  fit <- readRDS(file.path(models,measure,paste0(panel,"_fit.rds")))
  values <- cpm(fit$dge,normalized.lib.sizes = TRUE,log = TRUE,prior.count = 2)
  lines <- capture.output(write.table(values,quote = FALSE,sep = "\t",row.names = FALSE))
  text <- io$StringIO(paste(lines,collapse = "\n"))
  recovered <- as.matrix(reticulate::py_to_r(pd$read_table(text)))
  stopifnot(identical(colnames(recovered),colnames(values)),max(abs(values-recovered)) < 1e-12)
  rownames(recovered) <- rownames(values)
  recovered
}

# 16p2.2  Each half gets its own perturbed minus control mean
# Calculate in original member order. The first version uses all libraries
# and splits odd arms unequally. The second takes exactly three from each arm.
mean_by_gene <- function(x,ids) {
  selected <- strsplit(ids,";",fixed = TRUE)[[1]]
  Reduce("+",lapply(selected,function(id) x[,id]))/length(selected)
}
compare_halves <- function(row,x) {
  first <- mean_by_gene(x,row$kd_1)-mean_by_gene(x,row$ctrl_1)
  second <- mean_by_gene(x,row$kd_2)-mean_by_gene(x,row$ctrl_2)
  data.frame(row[c("panel","strategy","iteration")],n_genes = nrow(x),
             split_pearson = cor(first,second),split_spearman = cor(first,second,method = "spearman"))
}
example <- read.delim(file.path(out,"TRAP_KD","full_exon_split_assignments.tsv"))
brd4 <- import_cpm("exon","brd4")
split <- filter(example,panel == "brd4")[1, ]
print(split)
print(compare_halves(split,brd4))

# The full contrast supplies the expression filter and size factors on
# both halves. These correlations describe reliability, not a held-out fit.
for (i in seq_len(nrow(tests))) {
  measure <- tests$measure[i]
  prefix <- file.path(out,tests$stage[i],paste0("full_",measure,"_split_"))
  draws <- read.delim(paste0(prefix,"assignments.tsv"))
  results <- lapply(unique(draws$panel),function(name) {
    assignments <- filter(draws,panel == name)
    x <- import_cpm(measure,name)
    bind_rows(lapply(seq_len(nrow(assignments)),function(j) compare_halves(assignments[j, ],x)))
  })
  d <- bind_rows(results)
  print(d %>% group_by(panel,strategy) %>%
          summarise(median_r = median(split_pearson),n = n(),.groups = "drop"))
  readr::write_tsv(d,paste0(prefix,"reliability.tsv"))
  cat(prefix,nrow(d),"splits\n")
}
