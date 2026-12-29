# 65_gst_scale/section_65gs02_test_regions.R
# Which genomic bases contribute to the window and gene analyses?
# Unit    One 0-based half-open region or merged union of tested bases.
# Inputs  65ga08 autosomal windows and gene representatives, all February peaks,
#         run-5 gene-body calls used in 65p, and both manual mask files.
# Outputs 65_gst_scale/tables/ bed/*.bed, scale_genes.tsv, scale_windows.rds,
#         mask_intervals.tsv and peak_unions.tsv.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_scale/section_65gs02_test_regions.R

suppressPackageStartupMessages({library(dplyr);library(GenomicRanges)})
source("65_gst_scale/signal_grid.R")
beds <- file.path(scale_tables,"bed")
dir.create(beds,recursive=TRUE,showWarnings=FALSE)
dmr <- file.path(assay_root,"biomodal/downstream/modality/outputs/run-5/outputs_CG/Results",
           "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818/DMR_mc_control__mutant_20260402_191818.bed")
manual <- c(repository=file.path(assay_root,"lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed"),
            on_drive=file.path(bw_dir,"master_files/manual.mask.ultimate.bed"))
write_bed <- function(d,name) {
  write.table(d,file.path(beds,paste0(name,".bed")),sep="\t",row.names=FALSE,col.names=FALSE,quote=FALSE)
}

# 1. The four-column BED needs the source row number before any
# chromosome exclusion. The whole-window union, gain union and
# loss union count each covered base just once.
lab <- read_results("feb",c(key,"width","Fold","FDR"))
stopifnot(all(lab$end-lab$start+1L==lab$width))
windows <- lab %>% transmute(chrom=seqnames,a=start-1L,b=end,row_id=row_number()-1L,
        up=FDR<threshold & Fold>0,down=FDR<threshold & Fold<0)
auto <- windows %>% filter(chrom %in% autosomes) %>% arrange(chrom,a)
plus <- windows %>% filter(chrom %in% chromosomes)
feb <- read_gst("feb_windows.rds")
stopifnot(identical(windows$row_id[windows$chrom %in% autosomes],feb$peak_id))
write_bed(auto[c("chrom","a","b","row_id")],"win_all_id.sorted")
summary <- list()
groups <- list(all=rep(TRUE,nrow(auto)),up=auto$up,down=auto$down)
for (type in names(groups)) {
  x <- auto[groups[[type]],c("chrom","a","b")]
  write_bed(x,paste0("win_",type))
  g <- reduce(GRanges(x$chrom,IRanges(x$a+1L,x$b)))
  merged <- data.frame(chrom=as.character(seqnames(g)),a=start(g)-1L,b=end(g))
  write_bed(merged,paste0("win_",type,".merged"))
  summary[[type]] <- data.frame(type,n=nrow(x),bp=sum(x$b-x$a),merged=nrow(merged),merged_bp=sum(width(g)))
}
write_bed(plus[c("chrom","a","b")],"win_all_withX")
write_bed(plus[plus$up,c("chrom","a","b")],"win_up_withX")
saveRDS(plus,file.path(scale_tables,"scale_windows.rds"))
print(bind_rows(summary))
write_precise(bind_rows(summary),file.path(scale_tables,"peak_unions.tsv"))
cat(nrow(plus),"total and",sum(plus$up),"gain windows with chromosome X included\n")

# 2. Recreate the independent sorted gene BED. Keep the minimum q
# per gene symbol, resolving ties by source row before genomic sorting.
# Preserve the historical BED end and the restored final base separately.
raw <- data.table::fread(dmr,data.table=FALSE,header=TRUE,sep="\t")
genes <- raw %>% transmute(row=row_number(),chrom=paste0("chr",sub("^chr","",Chromosome)),
        a=Start,b=End,gene=Name,q=dmr_qvalue,difference=mod_difference) %>%
        arrange(q,row)
extra <- genes[duplicated(genes$gene),]
genes <- genes %>% distinct(gene,.keep_all=TRUE) %>% filter(chrom %in% autosomes) %>%
   mutate(meth=case_when(q>=threshold ~ "ns",difference>0 ~ "hyper",TRUE ~ "hypo"),restored_end=b+1L) %>%
   arrange(chrom,a)
prior <- read_gst("gene_windows.rds")
genes$source_order <- match(genes$gene,prior$gene)
stopifnot(!anyNA(genes$source_order),!anyDuplicated(genes$source_order),nrow(genes)==nrow(prior),
    all(genes$a==prior$a[genes$source_order]),all(genes$b==prior$b[genes$source_order]))
cat(nrow(raw),"rows,",nrow(extra),"duplicate symbols after the first,",nrow(genes),"eligible genes\n")
print(table(genes$meth))
cat("Median historical length",median(genes$b-genes$a),"\n")
write_bed(genes[c("chrom","a","b","gene","meth")],"genes")
write_bed(genes[c("chrom","a","b","gene")],"genes4")
write_precise(genes,file.path(scale_tables,"scale_genes.tsv"))
write_precise(extra,file.path(scale_tables,"gene_alternatives.tsv"))

# 3. The manual mask includes the bin containing the numeric BED
# end, even at a bin boundary. For DiffBind window masks the last
# covered base is b-1. Do not silently mix those rules.
masks <- lapply(manual,function(path) {
  x <- data.table::fread(path,header=FALSE,select=1:3,col.names=c("chrom","a","b"),data.table=FALSE)
  x[x$chrom %in% chromosomes,]
})
print(vapply(masks,nrow,1L))
write_precise(bind_rows(masks,.id="source"),file.path(scale_tables,"mask_intervals.tsv"))
cat("Saved scale regions and both manual masks in",scale_tables,"\n")
