# 29_coding/section_29c04_omissions.R
# Why are some merged RefSeq intervals absent from the test?
# Unit    One original RefSeq interval crossed with a candidate mask.
# Inputs  29c02 transcript unions, five laboratory interval masks and 03a protein-coding spans.
# Outputs 29_coding/tables/ mask identities, width strata, examples and reported status.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c04_omissions.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_regions.R")
out <- "29_coding/tables"
lab <- "/data2/rs_256/workdir"
mariner <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
paths <- c(lab=file.path(lab,"Func_annotation_v2/250123blacklist.bed"),
   encode_v2=file.path(lab,"milo/joint_state/h2az-joint-states-pipeline/resources/mm10-blacklist.v2.bed.gz"),
   merged=file.path(mariner,"abc/reference/mm10_merged_blacklist.bed"),
   cre_mask=file.path(mariner,"tads/cre_artifact_blacklist.bed"),
   gap=file.path(lab,"Func_annotation_v2/mm10_gaps.bed"))
unions <- fread(file.path(out,"h3k27me1_intervals.tsv.gz"),na.strings="NA")
masks <- lapply(paths,read_intervals)
manifest <- data.table(path=paths,n=vapply(masks,nrow,integer(1L)),sha=fingerprint(paths))
manifest[,key:=names(paths)]
write_precise(manifest,file.path(out,"h3k27me1_masks.tsv"))
saveRDS(masks,file.path(out,"masks.rds"))

# 29c04.1  Compare each mask to all omitted unions ----
# The BED starts and the one-base-earlier alternative imply slightly
# different overlaps. This diagnostic uses the original test status.
# A mask overlapping an omitted region need not have caused omission.
status <- copy(unions)
status[,reported:=tested]
status[,auto:=chrom %in% autos]
for (label in names(masks)) {
  status[,(label):=touching(unions,masks[[label]])>0L]
  status[,(paste0(label,"_left")):=touching(unions,masks[[label]],1L)>0L]
}
status[,any_mask:=merged | cre_mask]
status[,lab_or_encode:=lab | encode_v2]
status[,any_plus_gap:=any_mask | gap]
status[,c("tested","nr_only_test"):=NULL]
methods <- c(names(masks),paste0(names(masks),"_left"),"any_mask","lab_or_encode","any_plus_gap")
sets <- list(all=status,auto=status[auto==TRUE],auto_coding=status[auto & coding_member])
mask_counts <- rbindlist(lapply(names(sets),function(name) {
  x <- sets[[name]]
  rbindlist(lapply(methods,function(mask) {
    present <- x[[mask]]
    data.table(scope=name,mask=mask,unions=nrow(x),absent=sum(!x$reported),mask_n=sum(present),
       absent_mask=sum(!x$reported & present),absent_clean=sum(!x$reported & !present),
       reported_mask=sum(x$reported & present),reported_clean=sum(x$reported & !present))
  }))
}))
print(mask_counts[scope=="auto_coding"])
write_precise(mask_counts,file.path(out,"h3k27me1_mask_counts.tsv"))

# 29c04.2  Keep the full candidate denominator across lengths ----
bounds <- c(0,10000,50000,100000,200000,500000,1000000,Inf)
edge <- ifelse(is.finite(bounds),sprintf("%.1f",bounds),"inf")
labels <- paste0("[",head(edge,-1),", ",tail(edge,-1),")")
status[,width_group:=as.character(cut(span,bounds,right=FALSE,labels=labels))]
widths <- status[auto & coding_member,.(all_unions=.N,reported=sum(reported),median_length=median(as.numeric(span)),
      merged_mask=sum(merged),encode_v2=sum(encode_v2),up=sum(up),down=sum(down)),by=width_group]
setorder(widths,median_length)
print(widths)
write_precise(widths,file.path(out,"h3k27me1_length_groups.tsv"))
write_precise(status,file.path(out,"h3k27me1_status.tsv.gz"))

# 29c04.3  Follow the eight named examples through the masks ----
# The two coverage fractions differ for a union spanning several genes.
genes <- m25()[name %in% loci]
hit <- matches(genes,status)
x <- status[hit$j]
x[,symbol:=genes$name[hit$i]]
x[,M25_start:=genes$start[hit$i]]
x[,M25_end:=genes$end[hit$i]]
x[,overlap:=pmin(M25_end,end)-pmax(M25_start,start)]
x[,fraction_of_gene:=overlap/(M25_end-M25_start)]
x[,fraction_of_interval:=overlap/span]
examples <- x[,.(symbol,M25_start,M25_end,chrom,start,end,fraction_of_gene,fraction_of_interval,
                 NM,NR,reported,Fold,FDR,lab,merged,encode_v2,cre_mask,gap,members)]
print(examples[,.(symbol,chrom,start,end,reported,Fold,FDR,encode_v2)])
write_precise(examples,file.path(out,"h3k27me1_examples.tsv"))
cat("Saved all",nrow(status),"unions and five source masks in",out,"\n")
