# 65_gst_scale/section_65gs11c_gene_noise.R
# How large is the typical gene-level shift among libraries with the same genotype?
# Unit    A disjoint 1-versus-1 or 2-versus-2 comparison within an adult collection.
# Inputs  65gs11b alignment shares and 65ga01 library labels.
# Outputs 65_gst_scale/tables/ genebody_noise.tsv, noise_ranges.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_scale/section_65gs11c_gene_noise.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_scale/signal_grid.R")
source("65_gst_scale/gene_ratios.R")
adult <- subset(gst_libraries(),stage=="adult")
input <- read_scale("gene_ratios.rds")
stopifnot(identical(colnames(input$read_share$original),adult$track))

# 1. Always report B relative to A. Hold batch fixed and preserve
# the library order within each pair. The April pair supplies no
# within-genotype comparison.
compare <- function(x,batch,type,A,B) {
  stopifnot(!length(intersect(A,B)))
  value <- median_ratio(x,A,B)
  data.frame(batch,kind=type,A=paste(A,collapse="+"),B=paste(B,collapse="+"),median=value["median"],
             frac_neg=value["fraction"],n_genes=value["n"],row.names=NULL)
}
rows <- list()
for (endpoint in c("original","restored")) {
  x <- input$read_share[[endpoint]]
  comparisons <- list()
  for (batch in c("250724","250917")) {
    d <- adult[adult$batch==batch,]
    ctrl <- d$track[d$genotype=="ctrl"]
    mut <- d$track[d$genotype=="mut"]
    for (gt in c("ctrl","mut")) {
      links <- d$track[d$genotype==gt]
      label <- paste0("same_genotype_",gt)
      for (pair in combn(links,2,simplify=FALSE)) {
        comparisons[[length(comparisons)+1L]] <- compare(x,batch,paste0(label,"_1v1"),pair[1],pair[2])
      }
      # A set of four has three unordered partitions. Keep its
      # first listed sample on side A to avoid counting reversals.
      if (length(links)>=4) {
        for (four in combn(links,4,simplify=FALSE)) {
          for (mate in four[-1]) {
            A <- c(four[1],mate)
            comparisons[[length(comparisons)+1L]] <- compare(x,batch,paste0(label,"_2v2"),A,setdiff(four,A))
          }
        }
      }
    }

    # 2. All cross-genotype comparisons orient mutant minus control.
    # The September collection also supplies 100 two-of-five pairs.
    for (a in ctrl) for (b in mut) {
      comparisons[[length(comparisons)+1L]] <- compare(x,batch,"genotype_1v1",a,b)
    }
    if (batch=="250917") {
      for (a in combn(ctrl,2,simplify=FALSE)) for (b in combn(mut,2,simplify=FALSE)) {
        comparisons[[length(comparisons)+1L]] <- compare(x,batch,"genotype_2v2",a,b)
      }
    }
  }
  rows[[endpoint]] <- bind_rows(comparisons)
}
measure <- bind_rows(rows,.id="endpoint")
summary <- measure %>% group_by(endpoint,batch,kind) %>% summarise(n=n(),
   min=min(median),middle=median(median),max=max(median),largest=max(abs(median)),.groups="drop")
print(summary)
write_precise(measure,file.path(scale_tables,"genebody_noise.tsv"))
write_precise(summary,file.path(scale_tables,"noise_ranges.tsv"))
cat("Saved within-genotype and cross-genotype comparisons in",scale_tables,"\n")
