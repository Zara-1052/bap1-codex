# 66_noncg/section_66t3_gene_marks.R
# How was a chromatin mark and an adult DNA change assigned to each gene?
# Unit  one eligible gene symbol and one summit-based annotation per mark
# Inputs  06e genes, 66t0 symbols, ChIPseeker mm10 and four DiffBind tables
# Outputs  66_noncg/tables/legacy86/{gene_marks.rds,marks.tsv.gz,
#          ratio_exclusions.tsv,summits_*.tsv.gz}
# Working directory  research/R. Rscript 66_noncg/section_66t3_gene_marks.R

suppressPackageStartupMessages({
    library(data.table)
    library(GenomicRanges)
    library(TxDb.Mmusculus.UCSC.mm10.knownGene)
    library(ChIPseeker)
    library(org.Mm.eg.db)
})
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables/legacy86"
dir.create(out,showWarnings = FALSE)
lab <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),"mariner_hi-c/peaks")
files <- c(atac = "ATAC_allATAC",k27ac = "K27ac",k27me3 = "K27me3",k119ub = "K119ub")
beds <- c(ctcf = "CTCF.bed",ac = "beds/H3K27acCerebellumLate2.bed", me3 = "beds/H3K27me3CerebellumLate1.bed",
          k41 = "beds/H3K4me1CerebellumLate1.bed", k43 = "beds/H3K4me3CerebellumLate2.bed",
          bivalent = "beds/Bivalent_Cerebellum_Late.bed")
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
minimum <- .01
# The February H2AK119ub preprocessing used the older gene symbols.
# The later DiffBind table matches org.Mm.eg.db 3.21.0. Retain the
# alternative symbols for both neighboring releases at each summit.
symbols <- fread(file.path(out,"Entrez_symbols.tsv.gz"),colClasses = c(gene_id = "character"))
stopifnot(!anyDuplicated(symbols$gene_id))
calls <- readRDS("06_reported_regions/historical/annotations/gene_calls.rds")

# 66t3.1  Require a defined hydroxymethylated share in both groups
# Both marks use the minimum-q representative chosen for that symbol.
# Historical intervals in this assignment are used as written.
mc <- as.data.table(calls$adult_mc)[,.(gene,chr,start,end,mc_ctrl = mean_mod_group1,mc_mut = mean_mod_group2,
                       mc_diff = mod_difference,mc_q = dmr_qvalue,mc_sig = significant)]
hmc <- as.data.table(calls$adult_hmc)[,.(gene,hmc_ctrl = mean_mod_group1,hmc_mut = mean_mod_group2,
                       hmc_diff = mod_difference,hmc_q = dmr_qvalue,hmc_sig = significant)]
stopifnot(!anyDuplicated(mc$gene),!anyDuplicated(hmc$gene),setequal(mc$gene,hmc$gene))
d <- merge(mc,hmc,by = "gene")
d[, `:=`(total_ctrl = mc_ctrl + hmc_ctrl,total_mut = mc_mut + hmc_mut)]
d[, `:=`(ratio_ctrl = hmc_ctrl / total_ctrl,ratio_mut = hmc_mut / total_mut)]
d[, delta_ratio := ratio_mut - ratio_ctrl]
d[, eligible := is.finite(delta_ratio) & (total_ctrl >= minimum | total_mut >= minimum)]
write_precise(d[eligible == FALSE],file.path(out,"ratio_exclusions.tsv"))
genes <- d[eligible == TRUE]
genes[, dmr_status := fcase(mc_sig & hmc_sig,"Both mC+hmC DMR",mc_sig,"mC DMR only",hmc_sig,"hmC DMR only",
                        default = "Not DMR")]
setorder(genes,delta_ratio)
print(genes[, .N,by = dmr_status])

# 66t3.2  Recover the historical gene-range annotation. The earlier
# release called the residual class Other. The subsequent table used
# Unmarked. Neither label enters the summaries for the GST figure.
query <- GRanges(genes$chr,IRanges(genes$start,genes$end))
reference <- resize(GenomicFeatures::genes(txdb),width = 1L,fix = "start")
hit <- distanceToNearest(query,reference)
gap <- rep(NA_integer_,nrow(genes))
gap[queryHits(hit)] <- mcols(hit)$distance
near <- is.finite(gap) & gap <= 2000L
flags <- as.data.table(lapply(beds,function(file) {
    x <- fread(file.path(lab,file),header = FALSE,select = 1:3)
    countOverlaps(query,GRanges(x$V1,IRanges(x$V2,x$V3))) > 0L
}))
genes[, chromatin_state := flags[, fcase(near & k43 & !me3,"Active_Promoter",
             near & me3 & !ac,"Repressed_Promoter",bivalent,"Bivalent_Promoter",
             !near & me3,"Polycomb",!near & ac,"Active_Enhancer",
             !near & k41 & !ac & !me3,"Poised_Enhancer", default = "Unmarked")]]

# 66t3.3  Assign each summit and keep the nearest one per symbol
# ChIPseeker uses level gene. Resolve exact distance ties in input order.
# Retain each annotation so a normalized gene mean is never confused
# with the Fold of its nearest peak.
assign_mark <- function(label) {
    path <- file.path(lab,"diffbind",paste0(files[label],"_diffbind_results_summit_appended_ap.txt"))
    raw <- read.delim(path,stringsAsFactors = FALSE)
    include <- complete.cases(raw[,c("Summit_Chr","Summit_Start","Summit_End")])
    x <- raw[include,]
    loci <- GRanges(x$Summit_Chr,IRanges(x$Summit_Start,x$Summit_End),Fold = x$Fold,FDR = x$FDR,input = which(include))
    annotated <- ChIPseeker::annotatePeak(loci,TxDb = txdb,annoDb = "org.Mm.eg.db",level = "gene",verbose = FALSE)
    ann <- as.data.table(as.data.frame(annotated))[,.(input,entrez_id = as.character(geneId),
                    symbol_320 = SYMBOL,distanceToTSS,Fold,FDR)]
    mapped <- match(ann$entrez_id,symbols$gene_id)
    ann[, `:=`(SYMBOL = symbols$v321[mapped],symbol_322 = symbols$v322[mapped])]
    cat(label,sum(ann$SYMBOL != ann$symbol_320,na.rm = TRUE),"summits with revised symbols\n")
    write_precise(ann,file.path(out,paste0("summits_",label,".tsv.gz")))
    result <- ann[!is.na(SYMBOL) & SYMBOL != "",{
        j <- which.min(abs(distanceToTSS))
        .(fold = Fold[j],fdr = FDR[j],n_peaks = .N)
    },by = .(gene = SYMBOL)]
    names <- c("fold","fdr","n_peaks")
    setnames(result,names,paste(label,names,sep = "_"))
    cat(label,nrow(raw),"summits,",sum(!include),"missing coordinates,",nrow(ann),
        "assigned rows,",nrow(result),"named genes\n")
    result
}
for (label in names(files)) {
    measured <- assign_mark(label)
    genes <- merge(genes,measured,by = "gene",all.x = TRUE,sort = FALSE)
    invisible(gc(FALSE))
}
print(genes[gene == "Grip2"])
saveRDS(list(genes = genes,overlaps = flags,distance_to_tss = gap),file.path(out,"gene_marks.rds"))
write_precise(genes,file.path(out,"marks.tsv.gz"))
cat("Saved",nrow(genes),"eligible gene summaries and the contributing peaks under",out,"\n")
