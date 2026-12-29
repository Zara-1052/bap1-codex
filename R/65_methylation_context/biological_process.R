# 65_methylation_context/biological_process.R
# Reconstruct the GO biological-process terms and enrichment statistic
# from the local OrgDb and GO.db versions used for the independent audit.
source("65_methylation_context/information.R")
symbol_map <- function(symbols) {
  suppressMessages(AnnotationDbi::select(org.Mm.eg.db::org.Mm.eg.db,keys=unique(symbols),
    columns="ENTREZID",keytype="SYMBOL"))
}
process_genes <- function() {
  ontology <- AnnotationDbi::Ontology(GO.db::GOTERM)
  ids <- names(ontology)[ontology=="BP"]
  members <- suppressMessages(AnnotationDbi::mapIds(org.Mm.eg.db::org.Mm.eg.db,keys=ids,
      keytype="GOALL",column="ENTREZID",multiVals="list"))
  links <- unique(data.frame(ID=rep(ids,lengths(members)),entrez=unname(unlist(members))))
  links <- links[!is.na(links$entrez),]
  # Sort terms just as the query gene-to-term split does. A gene with
  # no biological process annotation is outside these denominators.
  labels <- sort(unique(links$ID))
  genes <- sort(unique(links$entrez))
  list(terms=labels,description=unname(AnnotationDbi::Term(GO.db::GOTERM)[labels]),genes=genes,
       id=match(links$ID,labels),gene=match(links$entrez,genes))
}
# Query is a subset of the supplied universe in all analyses here.
# Keep terms touched by the query and with 10–500 background genes.
# Each term is tested for an excess over sampling without replacement.
process_test <- function(query,catalog,universe=NULL,inclusive=FALSE) {
  genes <- catalog$genes
  eligible <- if(is.null(universe)) rep(TRUE,length(genes)) else genes %in% unique(universe)
  hit <- genes %in% unique(query)
  stopifnot(all(!hit | eligible))
  N <- sum(eligible)
  n <- sum(hit)
  counts <- function(mask) tabulate(catalog$id[mask[catalog$gene]],nbins=length(catalog$terms))
  k <- counts(hit)
  M <- counts(eligible)
  use <- k>0 & M>=10 & M<=500
  p <- phyper(k[use]-1,M[use],N-M[use],n,lower.tail=FALSE)
  bh <- p.adjust(p,"BH")
  q <- qvalue::qvalue(p,lambda=.05,pi0.method="bootstrap")$qvalues
  pass <- if (inclusive) p<=.05 & bh<=.05 & q<=.05 else bh<.05 & q<.05
  terms <- data.frame(ID=catalog$terms[use],Description=catalog$description[use],
      GeneRatio=paste(k[use],n,sep="/"),BgRatio=paste(M[use],N,sep="/"),
      pvalue=p,p.adjust=bh,qvalue=q,significant=pass)
  list(genes=query,universe=universe,values=terms[order(p),],eligible=N,drawn=n)
}
top_processes <- function(model) {
  d <- model$values[model$values$significant,]
  head(d[order(d$p.adjust),c("ID","Description","GeneRatio","BgRatio","p.adjust")],15)
}
