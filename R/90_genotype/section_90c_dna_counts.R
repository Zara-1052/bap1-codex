# 90_genotype/section_90c_dna_counts.R
# Does Bap1 coverage in each evoC pool agree with the independent Cre marker?
# Unit  one observed CpG in one library, including unclassified calls
# Inputs  01a pool key, 05a patch placements, mm10 and original indexed tables
# Outputs  90_genotype/tables/evoc_* and cre_marker_evoc.tsv
# Working directory  research/R. Rscript 90_genotype/section_90c_dna_counts.R

source("90_genotype/control_loci.R")
source("shared/formats.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
fasta <- "/data2/codex/work/reference_data/mm10.fa"
patches <- "05_support/tables/patch_placements.tsv"
registry <- "01_measurements/tables/library_qc.rds"
out <- "90_genotype/tables"
n_null <- 1500L
seed <- 20261219L
workers <- 3L
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# 90c.1  Follow the C in a CpG -------------------------------------------
# Quant tables report one-based starts, both strands together. The two
# 10 kb flanks avoid introns 5 and 12. Gaps stay outside the denominator.
pools <- as.data.table(readRDS(registry))[,.(library=sample_id,stage,condition,sex,batch)]
pools[,file:=file.path(repos,ifelse(stage=="adult","quant_CG_adult","bigwig/quant_CG"),
                       paste0(library,".genome.modc_quant.tsv.gz"))]
pools[,bytes:=file.size(file)]
stopifnot(!anyDuplicated(pools$library),all(pools$bytes>0),nrow(pools)==16L)
atoh1 <- data.table(chrom="chr6",start=63725000L,end=65735000L)
bap1[,locus:="Bap1"]
print(window_ranges(bap1))
print(pools[,.(stage,library,condition,batch,sex)])

# 90c.2  Match random regions on CpG density in the reference genome -------
# Apply the extra 50 kb margins only in this assay. Match both core and
# combined flanks, counting CG only when both bases are inside a window.
mask <- rbind(avoid,fread(patches)[category=="fix",.(chrom,start=start-50000L,end=end+50000L)])
trials <- draw_background(fasta,4L*n_null,seed,mask)
candidate <- trials[accepted==TRUE]
candidate[,locus:=paste(chrom,span_start,sep=":")]
all_loci <- rbind(bap1,candidate[,.(chrom,span_start,locus)],use.names=TRUE)
seqs <- reference_windows(fasta,all_loci$chrom,all_loci$span_start,span)
cpgs <- function(i) Biostrings::vcountPattern("CG",
    Biostrings::subseq(seqs,start=windows$start[i]+1L,end=windows$end[i]))
all_loci[,`:=`(ambiguous=as.integer(Biostrings::letterFrequency(seqs,"N"))>0,
               core_ref_cpg=cpgs(2),flank_ref_cpg=cpgs(1)+cpgs(3))]
target <- all_loci[locus=="Bap1"]
all_loci[,suitable:=!ambiguous & core_ref_cpg>=target$core_ref_cpg/2 &
          core_ref_cpg<=target$core_ref_cpg*2 & flank_ref_cpg>=target$flank_ref_cpg/2 &
          flank_ref_cpg<=target$flank_ref_cpg*2]
loci <- head(all_loci[suitable==TRUE],n_null+1L)
stopifnot(nrow(loci)==n_null+1,!anyDuplicated(loci$locus),loci$locus[1]=="Bap1")
all_loci[,selected:=locus %in% loci$locus]
print(all_loci[, .N,by=.(ambiguous,suitable,selected)])
write_precise(pools,file.path(out,"evoc_libraries.tsv"))
write_precise(merge(trials,all_loci,by=c("chrom","span_start"),all=TRUE),
              file.path(out,"evoc_draws.tsv.gz"))
write_precise(loci,file.path(out,"evoc_loci.tsv"))

# 90c.3  Query original calls directly ------------------------------------
# For a deletion test all calls count toward depth, including those without
# a confident chemical assignment. This differs from chapter 07's fraction.
requests <- rbind(window_ranges(loci),atoh1[,.(locus="Atoh1",chrom,part="marker",start,end)])
ranges <- GenomicRanges::GRanges(sub("^chr","",requests$chrom),
                               IRanges::IRanges(requests$start+1L,requests$end))
count_pool <- function(i) {
    pool <- pools[i]
    result <- Rsamtools::scanTabix(pool$file,param=ranges)
    stopifnot(length(result)==nrow(requests))
    fields <- tstrsplit(unlist(result,use.names=FALSE),"\t",fixed=TRUE,keep=c(1L,2L,7L))
    sites <- data.table(index=rep(seq_len(nrow(requests)),lengths(result)),chrom=paste0("chr",fields[[1]]),
                        pos=as.integer(fields[[2]]),num_total=as.integer(fields[[3]]))
    sites[,pos0:=pos-1L]
    bad <- sites[chrom!=requests$chrom[index] | pos0<requests$start[index] | pos0>=requests$end[index]]
    if (nrow(bad)) {print(bad[1]);stop(pool$library," returned out-of-range rows")}
    sites[,`:=`(locus=requests$locus[index],part=requests$part[index])]
    sites[,window:=fcase(part=="core","core",part=="marker" & pos0>=64725000 & pos0<64735000,"atoh1",
                         part=="marker","background",default="flank")]
    sites[,`:=`(stage=pool$stage,library=pool$library,condition=pool$condition)]
    counts <- sites[locus!="Atoh1",.(core=sum(num_total[window=="core"]),
                   flank=sum(num_total[window=="flank"]),core_cpg_rows=sum(window=="core"),
                   flank_cpg_rows=sum(window=="flank")),by=locus]
    # A region with no records contributes zero counts, then falls out of
    # a log-ratio analysis. Keep those regions at this measurement step.
    counts <- counts[loci[,.(locus)],on="locus"]
    setnafill(counts,fill=0L,cols=setdiff(names(counts),"locus"))
    counts[,`:=`(library=pool$library,stage=pool$stage,condition=pool$condition)]
    cat(pool$library,nrow(sites),"observed rows\n")
    list(counts=counts,sites=sites[locus %in% c("Bap1","Atoh1")])
}
first <- count_pool(1L)
print(first$sites[locus=="Bap1" & window=="core"][1:4])
others <- parallel::mclapply(2:nrow(pools),count_pool,mc.cores=workers)
results <- c(list(first),others)
bad <- !vapply(results,is.list,TRUE)
if (any(bad)) {print(results[[which(bad)[1]]]);stop("Pool extraction failed")}
coverage <- rbindlist(lapply(results,"[[","counts"))
sites <- rbindlist(lapply(results,"[[","sites"))
stopifnot(nrow(coverage)==nrow(pools)*nrow(loci),!anyDuplicated(sites,by=c("library","chrom","pos")))
write_precise(coverage,file.path(out,"evoc_counts.tsv.gz"))
write_precise(sites,file.path(out,"evoc_sites.tsv.gz"))

# 90c.4  The Atoh1 denominator is the observed rows on either side ----------
# The marker addresses Cre carriage. A positive signal need not mean that
# a pool lacks intact Bap1 copies.
marker <- sites[locus=="Atoh1",.(atoh1_calls=sum(num_total[window=="atoh1"]),
                 atoh1_cpg_rows=sum(window=="atoh1"),bg_calls=sum(num_total[window=="background"]),
                 bg_cpg_rows=sum(window=="background")),by=.(stage,library,label=condition)]
marker[,`:=`(assay="evoC_CG",atoh1_mean=atoh1_calls/atoh1_cpg_rows,bg_mean=bg_calls/bg_cpg_rows)]
marker[,atoh1_ratio:=atoh1_mean/bg_mean]
print(merge(marker[,.(stage,library,atoh1_ratio)],coverage[locus=="Bap1"],by=c("stage","library")))
write_precise(marker,file.path(out,"cre_marker_evoc.tsv"))
cat("Saved CpG counts, reference matches and Cre measurements in",out,"\n")
