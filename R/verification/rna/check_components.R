# From research/R in cleave run   Rscript verification/rna/check_components.R
# Independent base-R route to the intron-versus-junction results in 19m/n.
# Start from individual STAR gaps and measured tenth counts. No original
# estimates enter this calculation until the final comparison.
source("verification/rna/check_table.R")
out <- "19_long_genes/tables"
introns <- "17_introns/tables"
rna <- "10_rna/tables"
read <- function(dir,file) read.delim(file.path(dir,file),check.names = FALSE,quote = "",na.strings = c("","NA"))
genes <- subset(read(out,"component_genes.tsv.gz"),panel == "other" & measured_all)
libraries <- subset(read(rna,"public_rnaseq_biology.tsv"),stage == "adult")
libraries <- libraries[order(libraries$public_name), ]
samples <- libraries$public_name
stopifnot(!anyDuplicated(genes$gene_id),all(libraries$condition == rep(c("ctrl","mut"),each = 7)))
size <- read(rna,"adult_te_size_factors.tsv")
size <- size$size_factor[match(samples,size$sample)]
pieces <- read(introns,"intron_pairs_sense.tsv.gz")
gaps <- read(introns,"junction_support.tsv.gz")
body <- rowsum(as.matrix(pieces[samples]),pieces$gid)[genes$gid, ]
splice <- rowsum(as.matrix(gaps[samples]),gaps$gene_id)[genes$gene_id, ]
stopifnot(min(rowMeans(body)) >= 10,min(rowMeans(splice)) >= 10)
difference <- function(x) x[,8:14]-x[,1:7]
intron <- difference(log2(sweep(body+.5,2,size,"/")))
junction <- difference(log2(sweep(splice,2,size,"/")+.5))
stopifnot(max(abs(rowMeans(intron)-genes$intron_change)) < 1e-8,
          max(abs(rowMeans(junction)-genes$junction_change)) < 1e-8)
dna <- read(out,"intervals.tsv.gz")
dna <- dna[match(genes$gid,dna$gid), ]
h <- as.matrix(dna[grep("^evoC-Bap1-(ctrl|mut)-[MF](-B2)?_hmc$",names(dna))])
m <- as.matrix(dna[sub("hmc$","mc",colnames(h))])
stopifnot(ncol(h) == 8L,identical(sub("ctrl","mut",colnames(h)[1:4]),colnames(h)[5:8]))
share <- 100*h/(m+h)
target <- share[,5:8]-share[,1:4]
stopifnot(max(abs(rowMeans(target)-genes$adult_share_diff)) < 1e-6)
association <- subset(read(out,"component_effects.tsv.gz"),specification == "main" & read_cut == 10 & outcome == "share")
relative <- subset(read(out,"relative_effects.tsv.gz"),kind == "main" & cut == 10 & target == "share" &
                   metric == "intron_minus_junction")
context <- c("log_length","density","log_bp","log_junctions","mean_intron","mean_junction","mean_exon",
             "mean_salmon","normal_ex","P7_ex","P14_ex","adult_GC_defined_specificity","d4_signal","d8_signal","d14_signal")
signal <- function(x) mean(cov(x)[upper.tri(cov(x))])
rows <- list()
for (adjust in c("none","normal")) {
  design <- if (adjust == "none") matrix(1,nrow(genes),1) else cbind(1,as.matrix(genes[context]))
  ok <- complete.cases(design)
  residual <- function(y) lm.fit(design[ok, ,drop = FALSE],y[ok, ,drop = FALSE])$residuals
  a <- residual(intron)
  b <- residual(junction)
  y <- residual(target)
  for (method in c("rank","pearson","scaled_covariance")) {
    score <- switch(method,rank = function(x) cor(rowMeans(x),rowMeans(y),method = "spearman"),
      pearson = function(x) cor(rowMeans(x),rowMeans(y)),
      scaled_covariance = function(x) mean(cov(x,y))/sqrt(signal(x)*signal(y)))
    delta <- score(a)-score(b)
    value <- association$value[association$control == adjust & association$method == method &
                               association$measure == "intron_minus_junction"]
    stopifnot(length(value) == 1L,abs(delta-value) < 1e-7)
    rows[[length(rows)+1L]] <- data.frame(model = adjust,n = sum(ok),term = method,value = delta,source = value)
  }
  standardized <- rowMeans(y)/sqrt(mean(rowMeans(y)^2))
  ratios <- log2((body+.5)/(splice+.5))
  slopes <- coef(lm(ratios[ok, ] ~ standardized))[2, ]
  fit <- lm(slopes ~ relevel(factor(libraries$condition),"ctrl")+factor(libraries$age_days))
  estimate <- c(coef(fit)[2],confint(fit)[2, ])
  label <- if (adjust == "none") "none" else "abundance"
  observed <- unlist(relative[relative$control == label,c("delta","lo","hi")])
  stopifnot(max(abs(estimate-observed)) < 1e-7)
  rows[[length(rows)+1L]] <- data.frame(model = label,n = sum(ok),term = c("slope","low","high"),
                                        value = unname(estimate),source = unname(observed))
}
data <- do.call(rbind,rows)
print(data)
write.table(data,"verification/rna/component_check.tsv",sep = "\t",quote = FALSE,row.names = FALSE)
checks <- compare_sheet(data,"../investigations/long_genes/results/component_check.tsv","direct",
                        atol = 1e-9,rtol = 1e-9,signed = "value")
write_checks(checks,"verification/rna/19n_direct.tsv")
