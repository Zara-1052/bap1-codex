# 70_purkinje/section_70c_lab_shares.R
# What adult cerebellar signal entered the original comparison with Tet deletion?
# Unit: a gene symbol after selecting one regional call per modification.
# Inputs: 06e gene calls, six late peak BEDs and mm10 knownGene starts.
# Outputs: 70_purkinje/historical/demethylation_ratio_all_genes.tsv,
# tables/{lab_shares.rds,lab_exclusions.tsv,lab_state_geometry.tsv.gz}
# Working directory: research/R
# Rscript 70_purkinje/section_70c_lab_shares.R

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene)
  library(dplyr)
})
source("shared/precision.R")
root <- "70_purkinje"
tables <- file.path(root,"tables")
peak_dir <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/peaks")
calls <- readRDS("06_reported_regions/historical/annotations/gene_calls.rds")
cutoff <- .01
tss_radius <- 2000L
marks <- c("CTCF","H3K27ac","H3K27me3","H3K4me1","H3K4me3","Bivalent")
bed <- file.path(peak_dir,c("CTCF.bed",paste0("beds/",marks[2:5],"CerebellumLate",c(2,1,1,2),".bed"),
                            "beds/Bivalent_Cerebellum_Late.bed"))
data.table::setDTthreads(1L)

# 1. The 06e calculation kept the smallest q-value per symbol
# independently for M and H. Retain both locations for inspection.
m <- calls$adult_mc %>% dplyr::select(gene,chr,start,end,mc_ctrl=mean_mod_group1,mc_mut=mean_mod_group2,
                         mc_diff=mod_difference,mc_q=dmr_qvalue,mc_sig=significant)
h <- calls$adult_hmc %>% dplyr::select(gene,h_chr=chr,h_start=start,h_end=end,
                         hmc_ctrl=mean_mod_group1,hmc_mut=mean_mod_group2,
                         hmc_diff=mod_difference,hmc_q=dmr_qvalue,hmc_sig=significant)
unmatched_m <- anti_join(m,h,by="gene")
unmatched_h <- anti_join(h,m,by="gene")
joined <- inner_join(m,h,by="gene",relationship="one-to-one") %>%
  mutate(same_locus=chr==h_chr & start==h_start & end==h_end,total_ctrl=mc_ctrl+hmc_ctrl,
         total_mut=mc_mut+hmc_mut,ratio_ctrl=hmc_ctrl/total_ctrl,ratio_mut=hmc_mut/total_mut,
         delta_ratio=ratio_mut-ratio_ctrl,
         keep=!(total_ctrl<cutoff & total_mut<cutoff) & is.finite(ratio_ctrl) & is.finite(ratio_mut),
         dmr_status=case_when(mc_sig & hmc_sig~"Both mC+hmC DMR",mc_sig~"mC DMR only",
                              hmc_sig~"hmC DMR only",TRUE~"Not DMR"))
print(table(joined$keep,joined$same_locus))
lost <- bind_rows(unmatched_m=unmatched_m,unmatched_h=unmatched_h,
       denominator=filter(joined,!keep),.id="reason")
write_precise(lost,file.path(tables,"lab_exclusions.tsv"))
observed <- filter(joined,keep)

# 2. Adult labels use whole-gene overlaps in priority order.
# Nearby means distance at most 2 kb to any known start. This is
# not a promoter centered on the selected gene's own start.
tss <- resize(GenomicFeatures::genes(TxDb.Mmusculus.UCSC.mm10.knownGene),width=1L,fix="start")
peaks <- setNames(lapply(bed,function(path) data.table::fread(path,header=FALSE,
                 select=1:3,data.table=FALSE)),marks)
annotate_body <- function(x,delta=0L) {
  # The historical overlap treated supplied integers as inclusive.
  # The sensitivity restores GTF positions and converts peak BED starts.
  body <- GRanges(x$chr,IRanges(x$start+delta,x$end+delta))
  match <- distanceToNearest(body,tss)
  distance <- rep(NA_real_,nrow(x))
  distance[queryHits(match)] <- mcols(match)$distance
  promoter <- !is.na(distance) & distance<=tss_radius
  overlap <- as.data.frame(lapply(peaks,function(d) {
      peak <- GRanges(d$V1,IRanges(d$V2+delta,d$V3))
      countOverlaps(body,peak)>0
  }))
  state <- with(overlap,case_when(
    promoter & H3K4me3 & !H3K27me3~"Active_Promoter",
    promoter & H3K27me3 & !H3K27ac~"Repressed_Promoter",
    Bivalent~"Bivalent_Promoter",!promoter & H3K27me3~"Polycomb",
    !promoter & H3K27ac~"Active_Enhancer",
    !promoter & H3K4me1 & !H3K27ac & !H3K27me3~"Poised_Enhancer",TRUE~"Unmarked"))
  data.frame(gene=x$gene,distance,overlap,chromatin_state=state)
}
recorded <- annotate_body(observed,0L)
shifted <- annotate_body(observed,1L)
labels <- inner_join(recorded,shifted,by="gene",relationship="one-to-one",suffix=c("_recorded","_restored"))
print(table(recorded$chromatin_state,shifted$chromatin_state))
write_precise(labels,file.path(tables,"lab_state_geometry.tsv.gz"))

# 3. Keep the high-precision R table and the original text boundary
# used by the second comparison. The rule here excludes a gene only
# if both totals are small, unlike the later Purkinje cutoff.
observed$chromatin_state <- recorded$chromatin_state
observed <- arrange(observed,delta_ratio)
saveRDS(observed,file.path(tables,"lab_shares.rds"))
output <- observed %>% dplyr::select(gene,chr,start,end,mc_ctrl,mc_mut,mc_diff,mc_q,mc_sig,
           hmc_ctrl,hmc_mut,hmc_diff,hmc_q,hmc_sig,total_ctrl,total_mut,ratio_ctrl,ratio_mut,
           delta_ratio,dmr_status,chromatin_state)
print(head(output[c("gene","ratio_ctrl","ratio_mut","delta_ratio","chromatin_state")]))
write.table(output,file.path(root,"historical/demethylation_ratio_all_genes.tsv"),
            sep="\t",row.names=FALSE,quote=FALSE)
cat(nrow(output),"lab gene shares in",root,"\n")
