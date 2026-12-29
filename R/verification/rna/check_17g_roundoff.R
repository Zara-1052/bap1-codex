# Isolate the numerical behavior of tiny diagnostic gradients.
source("shared/formats.R")
source("19_long_genes/assays.R")
source("17_introns/intronic_windows.R")
raw <- read_long("17_introns/tables/intron_pairs_sense.tsv.gz")
stored <- read_long("../investigations/long_genes/results/gradient_genes.tsv.gz")
manifest <- read_long("10_rna/tables/public_rnaseq_biology.tsv")
labels <- grep("^RNAseq",names(raw),value = TRUE)
d <- manifest[match(labels,manifest$public_name), ]
x <- as.matrix(raw[labels])
rownames(x) <- raw$GeneID
a <- sum_tenths(raw,x,stored$gid,0:2)$counts
b <- sum_tenths(raw,x,stored$gid,7:9)$counts
np <- reticulate::import("numpy",convert = FALSE)
pd <- reticulate::import("pandas",convert = FALSE)
size <- reticulate::py_to_r(pd$read_table("10_rna/tables/adult_te_size_factors.tsv"))
s <- size$size_factor[match(labels,size$sample)]
design <- cbind(as.numeric(d$condition == "mut"),category_matrix(d$age_days))
beta <- solve(crossprod(design),t(design))[1, ]
coefficient <- reticulate::py_to_r(np$linalg$solve(crossprod(design),t(design)))[1, ]
cat("Largest beta difference",max(abs(beta-coefficient)),"\n")
alog <- function(x) reticulate::py_to_r(np$log2(sweep(x+.5,2,s,"/")))
ratio <- alog(b)-alog(a)
full <- readRDS("verification/rna/iterations/17g_second/gradient_genes_unrounded.rds")
compare <- data.frame(gid = stored$gid,measured = stored$measured,archive = stored$intronic_ratio,
      pure_R = full$intronic_ratio,
      F_matrix = as.numeric(reticulate::py_to_r(np$matmul(np$asfortranarray(ratio),coefficient))),
      C_matrix = as.numeric(reticulate::py_to_r(np$matmul(np$ascontiguousarray(ratio),coefficient))))
keep <- apply(sapply(compare[4:6],function(x) sign(x) != sign(compare$archive)),1,any)
print(compare[keep, ])
write.table(compare[keep, ],"verification/rna/17g_roundoff.tsv",sep = "\t",row.names = FALSE,quote = FALSE)
