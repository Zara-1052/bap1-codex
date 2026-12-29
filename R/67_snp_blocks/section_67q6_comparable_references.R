# 67_snp_blocks/section_67q6_comparable_references.R
# Is a proposed identity stable when reference libraries have different depths?
# Unit    One July 25 H2AK119ub query and a candidate reference on comparable windows.
# Inputs  67q5 likelihood terms and 67h putative animals.
# Outputs 67_snp_blocks/genome/identity/{published,recalculated}/{panels,winners,rna_margin}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67q6_comparable_references.R

source("shared/precision.R")
root <- file.path(Sys.getenv("SNP_SCAN_OUTPUT","67_snp_blocks/genome"),"identity")
animals <- read.delim("67_snp_blocks/tables/animals.tsv")
groups <- strsplit(animals$libraries,",",fixed=TRUE)
identity <- setNames(rep(animals$animal,lengths(groups)),unlist(groups))
data.table::setDTthreads(1L)

# 1. A total over fewer windows has fewer negative contributions.
# To compare references, show mean log probability per scored window
# alongside the sum. Also fit on windows confident in *every* reference.
# A common-window restriction can discard most discriminating alleles.
score_panel <- function(x,panel,scope) {
  if (panel=="RNA") x <- x[startsWith(x$ref,"RNAseq"),]
  if (scope=="common") {
    id <- paste(x$chrom,x$mb,sep=":")
    hits <- table(id)
    shared <- names(hits)[hits==length(unique(x$ref))]
    x <- x[id %in% shared,]
  }
  stopifnot(!anyDuplicated(x[c("ref","chrom","mb")]))
  scores <- aggregate(log_probability~ref,x,sum)
  n <- aggregate(log_probability~ref,x,length)$log_probability
  result <- data.frame(query=x$query[1],ref=scores$ref,panel,scope,windows=n,
                       loglik=scores$log_probability,mean_ll=scores$log_probability/n)
  result$sum_rank <- rank(-result$loglik,ties.method="min")
  result$mean_rank <- rank(-result$mean_ll,ties.method="min")
  result$delta_sum <- result$loglik-max(result$loglik)
  result$delta_mean <- result$mean_ll-max(result$mean_ll)
  result$linked <- identity[result$query]==identity[result$ref]
  result
}

for (version in c("published","recalculated")) {
  folder <- file.path(root,version)
  terms <- read.delim(file.path(folder,"terms.tsv.gz"))
  panels <- list()
  for (query in unique(terms$query)) {
    x <- terms[terms$query==query,]
    panels[[query]] <- rbind(score_panel(x,"all","available"),score_panel(x,"RNA","available"),
                             score_panel(x,"all","common"),score_panel(x,"RNA","common"))
  }
  scores <- do.call(rbind,panels)
  winners <- subset(scores,sum_rank==1L | mean_rank==1L)
  print(winners[c("query","ref","panel","scope","windows","sum_rank","mean_rank","linked")])
  write_precise(scores,file.path(folder,"panels.tsv"))
  write_precise(winners,file.path(folder,"winners.tsv"))

  # 2. The quoted RNA-only margins were calculated by rereading the
  # sums at two decimal places, then subtracting the competing RNAs.
  # Report the raw margin too, always positive for the best reference.
  rna <- subset(scores,panel=="RNA" & scope=="available")
  margin <- do.call(rbind,lapply(split(rna,rna$query),function(x) {
    x <- x[order(-x$loglik),]
    display <- as.numeric(sprintf("%.2f",x$loglik))
    data.frame(query=x$query[1],winner=x$ref[1],runner_up=x$ref[2],
      log_margin=x$loglik[1]-x$loglik[2],released_margin=display[1]-display[2],
      linked=x$linked[1])
  }))
  print(margin)
  write_precise(margin,file.path(folder,"rna_margin.tsv"))
  cat("Saved total and per-window scores to",folder,"\n")
}
