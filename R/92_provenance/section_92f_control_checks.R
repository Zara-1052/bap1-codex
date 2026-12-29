# 92_provenance/section_92f_control_checks.R
# Could an ambiguous sign, interval tie or background definition alter the result?
# Unit  one PC1 bin, RNA gene, H3K27me3 class assignment or background fraction
# Inputs  10 adjusted RNA, 22 classes, 26 controls and maps, 33a PC1 and lab BEDs
# Outputs  92_provenance/tables/checks/{directions,own_peak*,me3_sets,igg_*,rna_*}
# Working directory  research/R. Rscript 92_provenance/section_92f_control_checks.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
out <- "92_provenance/tables/checks"
lab <- "/data2/rs_256/workdir"
consensus <- file.path(lab,"Func_annotation_v2/subtracted_bedfiles/consensus")
targets <- c(ctrl_adult=file.path(consensus,"Epi/K27me3_ctrl.bed"),mut_adult=file.path(consensus,"Epi/K27me3_mut.bed"),
       p12_ctrl=file.path(consensus,"P12/P12_K27me3_ctrl.bed"),
       me3late2022=file.path(lab,"DPA/consensus_peaksets/220310index29H3K27me3LatePeakRegions_subtracted.bed"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
rna <- fread("10_rna/tables/salmon_adult_adjusted_genes.tsv",na.strings="NA")
pc <- as.data.table(readRDS("33_compartments/tables/pc1_bins.rds"))
up <- fread("/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_up.bed",
            header=FALSE,select=1:3,col.names=c("chrom","start","end"))
composition <- fread("26_background/tables/igg/igg_class_shares.tsv")
quintiles <- fread("26_background/tables/rna/map_rna_quintiles.tsv")

# 92f.1  Determine direction directly and keep the earlier selection error
# Both PC contrasts must be mutant minus control. The first audit attempt
# obtained an empty symbol-field search. Selecting gene_symbol resolves it.
direction <- rbindlist(lapply(c("adult","P13"),function(stage) {
    value <- function(key) pc[[paste0(stage,"_",key)]]
    delta <- value("mut")-value("ctrl")
    data.table(stage,rows=length(delta),missing=sum(is.na(delta)),dirty=sum(!pc$clean),
       max_diff=max(abs(value("change")-delta),na.rm=TRUE),reverse=cor(value("change"),-delta))
}))
failed <- which(names(rna)=="gene_name")
print(failed)
stopifnot("gene_symbol" %in% names(rna))
examples <- rna[gene_symbol %in% c("Eomes","Dnmt1","Bap1"),.(gene_id,gene_symbol,log2FoldChange,padj)]
print(direction)
print(examples)
write_precise(direction,file.path(out,"directions.tsv"))
write_precise(examples,file.path(out,"rna_examples.tsv"))
write_precise(quintiles,file.path(out,"rna_quintile_directions.tsv"))

# 92f.2  Does ordering the right endpoints matter for a gene's own peak? ----
# The earlier implementation searched ends in start order. A decreasing
# end would invalidate binary search. A peak ending exactly at the left
# limit was considered a hit, unlike a strict half-open overlap.
setorder(up,chrom,start)
orders <- up[,.(sites=.N,nonmonotone=sum(diff(end)<0),overlap=sum(tail(start,-1)<head(end,-1))),by=chrom]
print(orders[,lapply(.SD,sum),.SDcols=c("sites","nonmonotone","overlap")])
eligible <- rna[chrom %in% mouse_autosomes & in_model & is.finite(log2FoldChange)]
flags <- eligible[,{
    intervals <- up[up$chrom==.BY$chrom]
    # count the peak starts strictly before the right boundary
    high <- findInterval(end+5000L,intervals$start,left.open=TRUE)
    low <- findInterval(start-5000L,intervals$end,left.open=TRUE)
    sorted <- findInterval(start-5000L,sort(intervals$end),left.open=TRUE)
    exclusive <- findInterval(start-5000L,sort(intervals$end))
    list(gene_id=gene_id,gene_symbol=gene_symbol,start=start,end=end,
         original=high>low,ordered=high>sorted,half_open=high>exclusive)
},by=chrom]
print(flags[,.(genes=.N,order_changes=sum(original!=ordered),edge_changes=sum(original!=half_open))])
write_precise(flags,file.path(out,"own_peak.tsv.gz"))
write_precise(orders,file.path(out,"own_peak_order.tsv"))

# 92f.3  Is an alternative H3K27me3 target set also in the quiet comparator?
# Remove active, bivalent and unreadable bins before inspecting the labels.
# Each 50 bp start contributes once even under overlapping BED records.
masks <- lapply(targets,read_bed)
site_count <- function(id) {
    regions <- masks[[id]]
    by_chr <- lapply(mouse_autosomes,function(chr) {
        label <- readRDS(file.path("22_ubiquitin/tables/labels",paste0(chr,".rds")))$lab
        targets <- regions[chrom==chr]
        index <- IRanges::reduce(IRanges::IRanges(start=targets$start%/%50L+1L,
                                               end=(targets$end-1L)%/%50L+1L))
        edges <- integer(length(label)+1L)
        edges[IRanges::start(index)] <- 1L
        edges[IRanges::end(index)+1L] <- -1L
        keep <- head(cumsum(edges),-1L)>0 & !label %in% c(4,5,7)
        tabulate(label[keep]+1L,nbins=8L)
    })
    counts <- Reduce("+",by_chr)
    total <- sum(counts)
    data.table(set=id,Mb_after_exclusion=total*50/1e6,frac_me3_only=counts[7]/total,
          frac_quiet=sum(counts[1:2])/total,frac_flank=counts[3]/total,frac_ub_other=counts[4]/total,
          Mb_quiet=sum(counts[1:2])*50/1e6)
}
fractions <- rbindlist(lapply(names(targets),site_count))
print(fractions)
write_precise(fractions,file.path(out,"me3_sets.tsv"))

# 92f.4  How much common IgG-shaped background is mathematically admissible?
# Quiet is already the sum of two other rows. Exclude that duplicate when
# setting the upper limit. Both genotypes must retain positive responses.
bound <- composition[class!="quiet",.(class,ctrl=ub_ctrl/IgG_ctrl,mut=ub_mut/IgG_ctrl)]
grid <- c((0:11)*.05,seq(.6,min(bound$mut),by=.001))
sweep <- rbindlist(lapply(grid,function(b) {
    ctrl <- (composition$ub_ctrl-b*composition$IgG_ctrl)/(1-b)
    mut <- (composition$ub_mut-b*composition$IgG_ctrl)/(1-b)
    if (any(ctrl<=0 | mut<=0)) return(NULL)
    delta <- setNames(log2(mut/ctrl),composition$class)
    data.table(b,me3_only=delta["me3_only"],quiet=delta["quiet"],
               me3_minus_quiet=delta["me3_only"]-delta["quiet"])
}))
print(bound[ctrl==min(ctrl) | mut==min(mut)])
print(sweep[c(1,.N)])
write_precise(bound,file.path(out,"igg_limits.tsv"))
write_precise(sweep,file.path(out,"igg_sweep.tsv"))
cat("Saved sign, region and background checks in",out,"\n")
