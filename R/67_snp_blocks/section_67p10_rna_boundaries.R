# 67_snp_blocks/section_67p10_rna_boundaries.R
# How sensitive is the adult result to placing the first boundary at 47.5 Mb?
# Unit    A tested adult gene, with two independent Salmon quantification runs.
# Inputs  Both 10d adult model tables and four historical or proposed intervals in 67p9.
# Outputs 67_snp_blocks/regional/{adult_boundary_tests,adult_local_genes}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67p10_rna_boundaries.R

source("shared/precision.R")
source("63_chromatin_identity/retention.R")
out <- "67_snp_blocks/regional"
areas <- read.delim(file.path(out,"region_masks.tsv"))
paths <- c(retained="10_rna/tables",requantified="10_rna/requantified/models")
gene_file <- "salmon_adult_adjusted_genes.tsv"
data.table::setDTthreads(1L)

# 1. Retain one gene per versioned ID and use the BH-adjusted
# significance test *within each genome-wide DESeq2 fit*. The fit
# itself is unchanged when moving an interval boundary.
read_genes <- function(path) {
  d <- read.delim(file.path(path,gene_file))
  d <- subset(d,in_model & !is.na(padj))
  stopifnot(!anyDuplicated(d$gene_id))
  d$positive <- d$padj<.05
  d$mid <- (d$start+d$end)/2
  d$autosome <- d$chrom %in% paste0("chr",1:19)
  d
}
models <- lapply(paths,read_genes)
example <- subset(models$retained,chrom=="chr8" & start<49e6 & end>47.5e6)
print(example[c("gene_id","gene_symbol","start","end","mid","log2FoldChange","padj")])

# 2. The original midpoint rule places Trappc11 in the wider core.
# Its start is outside. A fully contained rule excludes that gene,
# while any overlap can admit other genes crossing the boundary.
membership <- function(d,lo,hi,rule) {
  location <- switch(rule,
    midpoint=d$mid>=lo & d$mid<hi,
    overlap=d$end>lo & d$start<hi,
    contained=d$start>=lo & d$end<=hi)
  d$chrom=="chr8" & location
}
estimate <- function(d,inside) {
  hit <- d$positive
  a <- sum(hit & inside)
  b <- sum(!hit & inside)
  c <- sum(hit & !inside)
  e <- sum(!hit & !inside)
  p <- fisher.test(rbind(c(a,b),c(c,e)))$p.value
  ci <- retained_odds(a,b,c,e,conditional=TRUE)
  data.frame(inside=a+b,hits=a,outside=c+e,other_hits=c,odds=ci[1],lo=ci[2],hi=ci[3],p,row.names=NULL)
}

# 3. Apply Holm adjustment to the four interval P values within
# each fixed set of model, assignment and background choices. This
# covers this specific sensitivity only. Other choices made
# in the original study and spatial correlations remain unadjusted.
scenario <- expand.grid(model=names(models),assignment=c("midpoint","overlap","contained"),
                         background=c("genome","autosomes"),stringsAsFactors=FALSE)
tests <- lapply(seq_len(nrow(scenario)),function(i) {
  settings <- scenario[i,]
  d <- models[[settings$model]]
  if (settings$background=="autosomes") d <- subset(d,autosome)
  rows <- lapply(seq_len(nrow(areas)),function(j) {
    inside <- membership(d,areas$lo[j],areas$hi[j],settings$assignment)
    data.frame(settings,rule=areas$rule[j],estimate(d,inside),row.names=NULL)
  })
  result <- do.call(rbind,rows)
  result$holm_four <- p.adjust(result$p,method="holm")
  result
})
tests <- do.call(rbind,tests)
print(subset(tests,rule=="minority_core"))
write_precise(tests,file.path(out,"adult_boundary_tests.tsv"))

# 4. Preserve each nearby gene's interval decisions in both fits,
# including genes excluded from one fit by independent filtering.
assignments <- do.call(rbind,lapply(names(models),function(model) {
  d <- subset(models[[model]],chrom=="chr8" & start<72e6 & end>30e6)
  g <- data.frame(model,d[c("gene_id","gene_symbol","chrom","start","end","mid","strand",
                              "baseMean","log2FoldChange","padj","positive")])
  for (j in seq_len(nrow(areas))) {
    for (rule in c("midpoint","overlap","contained")) {
      g[[paste(areas$rule[j],rule,sep="_")]] <- membership(d,areas$lo[j],areas$hi[j],rule)
    }
  }
  g
}))
print(subset(assignments,positive & minority_core_midpoint & !initial_core_midpoint,
   select=c(model,gene_id,gene_symbol,padj,minority_core_contained)))
write_precise(assignments,file.path(out,"adult_local_genes.tsv"))
cat("Saved the boundary-sensitivity estimates and assignments in",out,"\n")
