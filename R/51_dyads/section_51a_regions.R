# 51_dyads/section_51a_regions.R
# Which regions can distinguish a change at one CpG from the average
# change across its neighbors? Unit: a body, grid bin or selected summit.
# Inputs: 47d coding and 25 kb masks, 47b,l activity, 40a peak metadata,
# 41 Frank landmarks. Outputs: 51_dyads/tables/{panels.rds,populations.tsv,
# gene_eligibility.tsv.gz,peak_eligibility.tsv.gz}. Working directory: research/R
# Rscript 51_dyads/section_51a_regions.R

suppressPackageStartupMessages(library(dplyr))
source("shared/decimal_input.R")
source("shared/quantile_bins.R")
source("shared/precision.R")
tables <- "51_dyads/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
activity <- "47_progression/tables"
summits <- "40_spatial/panels"
marks <- c("atac","ub","ring","ac","me3")
data.table::setDTthreads(2L)
pools <- read.delim(file.path(activity,"pools.tsv"))
stopifnot(all(pools$stage==rep(c("P12","adult"),each=8)),
          all(pools$condition==rep(c("control","mutant"),each=4,times=2)),
          all(pools$sex==rep(c("female","female","male","male"),4)),
          all(pools$batch==c(rep(3,8),rep(1:2,4))))
write_precise(pools,file.path(tables,"pools.tsv"))

# 1. Keep shared-position support from 47d. The long group here is
# based on length alone among eligible vM25 bodies. It is broader than
# the separate vM10 panel in chapter 19.
coding <- readRDS("47_progression/measurements/genes.rds")$regions
grid <- readRDS("47_progression/measurements/grid.rds")$regions
coding$eligible <- coding$clean & coding$ncg>=20
genes <- filter(coding,eligible)
bins <- filter(grid,clean,ncg>=20)
stopifnot(!anyDuplicated(bins[c("chrom","start")]),all(bins$start%%25000L==0),
          all(bins$end-bins$start==25000L),!anyDuplicated(genes$id))
panels <- list(genes=genes,no_gene_overlap=filter(genes,!overlapping_gene),
               long_genes=filter(genes,length>=100000))

# 2. Use d14 at the labeled cells' nominal age P20. Recompute
# fifths twice, first across all eligible genes and then only among
# the 1,221 early responders. The two rankings need not agree.
reference <- filter(tsv_decimal(file.path(activity,"reference_signal.tsv.gz"),c("panel","id","d14")),panel=="genes")
early <- filter(tsv_decimal(file.path(activity,"switch_genes.tsv.gz"),c("id","early_class")),early_class)
stopifnot(!anyDuplicated(reference$id),!anyDuplicated(early$id),all(early$id %in% genes$id))
genes$d14 <- reference$d14[match(genes$id,reference$id)]
stopifnot(all(is.finite(genes$d14)))
genes$fifth <- quantile_bins(genes$d14,5,FALSE)
genes$called <- genes$id %in% early$id
genes$called_fifth <- NA_integer_
genes$called_fifth[genes$called] <- quantile_bins(genes$d14[genes$called],5,FALSE)
print(table(genes$fifth,genes$called_fifth,useNA="ifany"))
for (k in c(1,5)) panels[[paste0("P20_Q",k)]] <- filter(genes,fifth==k)
for (k in c(1,5)) panels[[paste0("P12_called_P20_Q",k)]] <- filter(genes,called_fifth==k)
panels$grid <- bins
audit <- left_join(coding,genes[c("id","d14","fifth","called","called_fifth")],by="id",relationship="one-to-one")
write_precise(audit,file.path(tables,"gene_eligibility.tsv.gz"))

# 3. The adult ATAC and histone panels follow the original peak-level
# selection and control geometry. Preserve the signed comparison, center
# and exclusions for each mark. Distal means farther than 2 kb from
# a TSS and outside an island under the original summit annotation.
decisions <- list()
for (mark in marks) {
  x <- readRDS(file.path(summits,paste0(mark,"_metadata.rds"))) %>%
    mutate(id=paste(mark,row,sep="_"),distal=tss_dist>2000 & !cgi)
  decisions[[mark]] <- x %>% dplyr::select(id,chrom,center,direction,clean,clean_2k,n_core,n_flank,
                                           selected,isolated,tss_dist,cgi,distal)
  for (sign in c("gain","loss","other")) {
    label <- paste(mark,sign,sep="_")
    selected <- filter(x,selected,direction==sign)
    panels[[label]] <- selected
    if (mark=="atac" && sign!="other") {
      panels[[paste0(label,"_isolated")]] <- filter(selected,isolated)
      panels[[paste0(label,"_distal")]] <- filter(selected,distal)
    }
  }
}
write_precise(bind_rows(decisions),file.path(tables,"peak_eligibility.tsv.gz"))

# 4. A normal reference can classify sites independently of Bap1.
# Preserve the interval midpoint used after mapping Frank's landmarks.
frank <- readRDS("41_development/tables/frank/anchors.rds") %>%
  mutate(id=paste0("frank_",row_number()-1L))
for (tag in c("Early","Late","Both"))
  panels[[paste0("frank_",tag)]] <- filter(frank,clean,distal,ac_class==tag)
stopifnot(!anyDuplicated(names(panels)),all(vapply(panels,function(x) !anyDuplicated(x$id),TRUE)))
summary <- data.frame(panel=names(panels),n=vapply(panels,nrow,1L),
                    windows=vapply(panels,function(x) if ("ncg" %in% names(x)) "body" else "core and flank",""),
                    row.names=NULL)
print(summary)
write_precise(summary,file.path(tables,"populations.tsv"))
saveRDS(panels,file.path(tables,"panels.rds"))
cat("Selected profiles and complete membership tables in",tables,"\n")
