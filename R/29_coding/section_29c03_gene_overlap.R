# 29_coding/section_29c03_gene_overlap.R
# How often does a RefSeq union identify one coding gene in both GENCODE releases?
# Unit    One tested autosomal union, with all intersecting coding genes.
# Inputs  29c02 unions, 03a vM25 and 10a vM10 gene intervals, Cre and artifact masks.
# Outputs 29_coding/tables/ autosomal crosswalk, ambiguous intervals and counts.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c03_gene_overlap.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
out <- "29_coding/tables"
all <- fread(file.path(out,"h3k27me1_intervals.tsv.gz"),na.strings="NA")
intervals <- all[tested==TRUE & chrom %in% autos]
current <- m25()
earlier <- m10()[,.(chrom,start,end,name=gene_symbol,ensembl=gene_id_unversioned)]
repos <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
cre <- read_intervals(file.path(repos,"tads/cre_artifact_blacklist.bed"))
artifact <- read_intervals(file.path(repos,"abc/reference/mm10_merged_blacklist.bed"))

# 29c03.1  A coding overlap may be partial or shared ----
# Test exact BED endpoints and an alternative left boundary one
# base earlier. The stricter rule requires a single hit with at
# least 80% coverage of both intervals.
map_genes <- function(x,g,prefix) {
  hits <- matches(x,g)
  i <- hits$i
  j <- hits$j
  overlap <- pmin(x$end[i],g$end[j])-pmax(x$start[i],g$start[j])
  width <- pmax(x$end[i]-x$start[i],g$end[j]-g$start[j])
  stopifnot(all(overlap>0 & overlap<=width))
  hits[,c("fraction","symbol","ensembl"):=list(overlap/width,g$name[j],g$ensembl[j])]
  matches_by_row <- hits[,.(gene=paste(symbol,collapse=","),id=paste(ensembl,collapse=","),
                            reciprocal_max=max(fraction)),by=i]
  idx <- match(seq_len(nrow(x)),matches_by_row$i)
  count <- tabulate(i,nbins=nrow(x))
  extra <- touching(x,g,1L)-count
  stopifnot(all(extra>=0L))
  details <- data.table(overlap=count,end_shift=extra,none=count==0L,one=count==1L,
                        multi=count>=2L,gene=matches_by_row$gene[idx],id=matches_by_row$id[idx],
                        reciprocal_max=fcoalesce(matches_by_row$reciprocal_max[idx],0))
  details[,unambiguous:=one & reciprocal_max>=.8]
  setnames(details,paste0(prefix,"_",names(details)))
  details
}
v25 <- map_genes(intervals,current,"M25")
print(head(v25[M25_multi==TRUE]))
v10 <- map_genes(intervals,earlier,"M10")
annotated <- cbind(intervals,v25,v10)
annotated[,neither_annotation:=M10_none & M25_none]
annotated[,nr_neither_annotation:=nr_only & neither_annotation]
annotated[,both_unique:=M10_unambiguous & M25_unambiguous & M10_id==M25_id]
annotated[,both_multi:=M10_multi & M25_multi]
annotated[,unshared:=touching(intervals,intervals)==1L]
annotated[,cre:=touching(intervals,cre)>0L]
annotated[,artifact:=touching(intervals,artifact)>0L]
annotated[,clean:=!cre & !artifact]
stopifnot(all(annotated$unshared),!anyNA(annotated$both_unique))
print(annotated[,.(n=.N,up=sum(up),down=sum(down)),by=.(both_unique,nr_only)])

# 29c03.2  Track the reported directions through each restriction ----
# The historical analysis used the non-mitochondrial count even
# though a subset lacked coding features. Identify the contributing
# intervals in each subgroup before listing its counts.
populations <- list(eligible_transcript_unions=all,untested=all[tested==FALSE],
          figS5=all[tested==TRUE & chrom!="chrM"],autosomes=annotated,clean=annotated[clean==TRUE])
characteristics <- c("nr_only","coding_member","mixed_NM_NR","multi_tx","two_strands")
crosswalk <- c(grep("^M(10|25)_(none|one|multi|unambiguous|end_shift)$",names(annotated),value=TRUE),
               "neither_annotation","nr_neither_annotation","both_unique","both_multi")
description <- rbindlist(lapply(names(populations),function(label) {
  x <- populations[[label]]
  fields <- intersect(c(characteristics,crosswalk),names(x))
  rbindlist(lapply(fields,function(field) {
    flag <- x[[field]]>0
    data.table(pop=label,attribute=field,n=nrow(x),n_with=sum(flag),n_other=sum(!flag),
       up=sum(x$up),down=sum(x$down),up_with=sum(x$up[flag]),down_with=sum(x$down[flag]),
       up_other=sum(x$up[!flag]),down_other=sum(x$down[!flag]))
  }))
}))
print(description[pop=="figS5" | (pop=="autosomes" & attribute=="both_unique")])
write_precise(annotated,file.path(out,"h3k27me1_autosomes.tsv.gz"))
write_precise(description,file.path(out,"h3k27me1_interpretation.tsv"))
write_precise(annotated[both_unique==FALSE],file.path(out,"unresolved_ensembl.tsv.gz"))
cat("Saved all coordinate matches and omissions in",out,"\n")
