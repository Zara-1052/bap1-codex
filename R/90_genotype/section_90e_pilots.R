# 90_genotype/section_90e_pilots.R
# Can we detect the same deletion in four shallow single-mouse pilots?
# Unit  WGBS CpG strand calls or EM-seq non-CG positions in a local window
# Inputs  original .cov.gz files and non-CG BigWigs, mm10.fa and index
# Outputs  90_genotype/tables/pilot_{counts,draws,windows}.tsv.gz
# Working directory  research/R. Rscript 90_genotype/section_90e_pilots.R

source("90_genotype/control_loci.R")
source("shared/formats.R")
wgbs <- "/data2/codex/repos/mariner_hi-c/biomodal/qc-compare/wgbs/bismark/methylation_calls/methylation_coverage"
em <- "/data2/codex/repos/sdsc/noncg_bigwigs/bigwigs/emseq"
fasta <- "/data2/codex/work/reference_data/mm10.fa"
mice <- c("ctrl_3139","ctrl_3200","mut_3201","mut_3391")
out <- "90_genotype/tables"
n_null <- 1500L
seed <- 20261219L+11L
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# 90e.1  Count eligible CH positions within the exact pilot windows --------
# Each C on the forward strand and each reverse-strand C (a reference G)
# contributes unless it belongs to a CG within the same clipped interval.
# Require unambiguous reference in the whole 24 kb span before clipping.
trials <- draw_background(fasta,n_null*3L,seed)
candidates <- trials[accepted==TRUE]
seqs <- reference_windows(fasta,candidates$chrom,candidates$span_start,span)
candidates[,ambiguous:=as.integer(Biostrings::letterFrequency(seqs,"N"))>0]
chosen <- head(candidates[ambiguous==FALSE],n_null)
trials[candidates,on="trial",ambiguous:=i.ambiguous]
trials[,selected:=trial %in% chosen$trial]
loci <- rbind(bap1[,.(locus="Bap1",chrom,span_start)],
              chosen[,.(locus=paste(chrom,span_start,sep=":"),chrom,span_start)])
stopifnot(nrow(loci)==n_null+1L,!anyDuplicated(loci$locus))
write_precise(trials,file.path(out,"pilot_draws.tsv.gz"))
requests <- window_ranges(loci)
seqs <- reference_windows(fasta,requests$chrom,requests$start,requests$end-requests$start)
requests[,eligible:=rowSums(Biostrings::letterFrequency(seqs,c("C","G")))-2L*Biostrings::vcountPattern("CG",seqs)]
print(requests[locus=="Bap1"])

# 90e.2  WGBS measures counts, including unmethylated calls ---------------
# Assign each strand by its own reference position. Use cumulative sums
# with the last observation strictly before each boundary.
bismark_counts <- function(mouse) {
    file <- file.path(wgbs,paste0("Bap1_Math1_",mouse,"_1_val_1_bismark_bt2_pe.deduplicated.bismark.cov.gz"))
    x <- fread(file,header=FALSE,select=c(1L,2L,5L,6L),col.names=c("chrom","pos","m","u"))
    x[,`:=`(start=pos-1L,calls=m+u)]
    setorder(x,chrom,start)
    row_ids <- split(seq_len(nrow(x)),x$chrom)
    z <- copy(requests)
    z[,wgbs_calls:={
        rows <- row_ids[[chrom[1]]]
        before <- c(0,cumsum(x$calls[rows]))
        idx <- function(bound) findInterval(bound-1L,x$start[rows])+1L
        before[idx(end)]-before[idx(start)]
    },by=chrom]
    cat(mouse,nrow(x),"WGBS positions\n")
    z
}

# 90e.3  The pilot EM tracks report fractions, so use an occupancy proxy ---
# One explicitly observed zero counts as one site. A missing position
# contributes nothing. Keep interval counts separately for each flank.
observed_sites <- function(mouse,z) {
    f <- reticulate::import("pyBigWig",convert=FALSE)$open(file.path(em,paste0(mouse,".nonCG.bw")))
    on.exit(f$close())
    observed <- vapply(seq_len(nrow(z)),function(i) {
        records <- f$intervals(z$chrom[i],as.integer(z$start[i]),as.integer(z$end[i]))
        if (is.null(records) || inherits(records,"python.builtin.NoneType")) return(0L)
        as.integer(reticulate::py_len(records))
    },1L)
    z[,`:=`(library=mouse,em_observed=observed)]
    z
}
measurements <- rbindlist(lapply(mice,function(mouse) observed_sites(mouse,bismark_counts(mouse))))
write_precise(measurements,file.path(out,"pilot_windows.tsv.gz"))

# 90e.4  Estimate effective coverage after pooling the two flanks -----------
# Under a homogeneous Poisson model, Pr(no observation) = exp(-depth).
# This is an assumption. The inferred effective count is not a read count.
wide <- measurements[,.(core=sum(wgbs_calls[part=="core"]),flank=sum(wgbs_calls[part!="core"]),
                         core_obs=sum(em_observed[part=="core"]),flank_obs=sum(em_observed[part!="core"]),
                         core_elig=sum(eligible[part=="core"]),flank_elig=sum(eligible[part!="core"])),
                    by=.(library,locus)]
counts <- wide[,.(assay="pilot_WGBS_CG",library,locus,core,flank)]
depth <- copy(wide)
depth[,`:=`(assay="pilot_EM_CH_sites",core=-log(1-core_obs/core_elig)*core_elig,
           flank=-log(1-flank_obs/flank_elig)*flank_elig)]
combined <- rbind(counts,depth,fill=TRUE)
combined[,`:=`(stage="adult",condition=ifelse(startsWith(library,"ctrl"),"control","mutant"))]
print(combined[locus=="Bap1"])
write_precise(combined,file.path(out,"pilot_counts.tsv.gz"))
cat("Saved",nrow(combined),"pilot measurements in",out,"\n")
