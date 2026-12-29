# 65_gst_scale/gene_ratios.R
# The statistic is a median over genes after averaging the library
# measurements for each genotype. Preserve nonfinite values so the
# reader can inspect the changing denominator.
ratio_by_gene <- function(x,control,mutant) {
  a <- rowMeans(x[,control,drop=FALSE])
  b <- rowMeans(x[,mutant,drop=FALSE])
  log2(b/a)
}
median_ratio <- function(x,control,mutant) {
  r <- ratio_by_gene(x,control,mutant)
  good <- is.finite(r)
  c(n=sum(good),median=median(r[good]),fraction=mean(r[good]<0))
}
peak_classes <- function(peak) {
  symbol <- peak$SYMBOL
  eligible <- which(!is.na(symbol) & nzchar(symbol))
  gain <- peak$FDR<.05 & peak$Fold>0
  loss <- peak$FDR<.05 & peak$Fold<0
  vapply(split(eligible,symbol[eligible]),function(i) {
    if(any(gain[i])) "Has UP peak(s)" else if(any(loss[i])) "Has DOWN peak(s) only" else "No significant peaks"
  },"")
}
batch_groups <- function(ad) {
  masks <- lapply(c("250724","250917","260404"),function(batch) ad$batch==batch)
  names(masks) <- c("250724","250917","260404")
  c(masks,list("8v8_all_adult"=rep(TRUE,nrow(ad)),"7v7_diffbind14"=ad$batch!="260404"))
}
