# 90_genotype/section_90a_deletion_maps.R
# Are contacts depleted inside the floxed Bap1 exons in labelled mutants?
# Unit  raw ends per 1 kb bin in a Juicer library, within a 25 kb block
# Inputs  mm10.fa and index, 12 unmerged observed Hi-C maps from GENOVA
# Outputs  90_genotype/tables/hic_* and hic_bins/ with all local counts
# Working directory  research/R. Rscript 90_genotype/section_90a_deletion_maps.R

source("90_genotype/juicer.R")
source("90_genotype/control_loci.R")
fasta <- "/data2/codex/work/reference_data/mm10.fa"
genova <- "/data2/rs_256/hic/GENOVA/hic"
out <- "90_genotype/tables"
bins <- file.path(out,"hic_bins")
n_null <- 300L
seed <- 20261219L+7L
workers <- 4L
dir.create(bins,showWarnings=FALSE,recursive=TRUE)

# 90a.1  Which maps and which control loci? ---------------------------------
# These age labels are tested against merged maps in 90b. Hi-C rounds each
# candidate down to the 1 kb grid *after* masking its original 24 kb span.
libraries <- data.table(stage=rep(c("adult","P13"),each=6),
                        library=paste0(rep(c("ctrl_M","mut_M"),each=3),1:3))
libraries[,condition:=ifelse(startsWith(library,"ctrl"),"control","mutant")]
libraries[,path:=file.path(genova,paste0(stage,"_reps"),paste0(library,".hic"))]
libraries[,bytes:=file.size(path)]
if (anyNA(libraries$bytes)) {print(libraries[is.na(bytes)]);stop("Missing .hic map")}
trials <- draw_background(fasta,3L*n_null,seed)
trials[,block:=span_start%/%1000L*1000L]
candidate <- trials[accepted==TRUE]
seqs <- reference_windows(fasta,candidate$chrom,candidate$block,25000L)
candidate[,ambiguous:=as.integer(Biostrings::letterFrequency(seqs,"N"))>0]
trials[candidate,on="trial",ambiguous:=i.ambiguous]
keep <- head(candidate[ambiguous==FALSE],n_null)
trials[,selected:=trial %in% keep$trial]
loci <- rbind(data.table(locus="Bap1",chrom="chr14",block=31243000L),
              keep[,.(locus=paste(chrom,block,sep=":"),chrom,block)])
stopifnot(nrow(loci)==n_null+1,!anyDuplicated(loci$locus))
print(trials[, .N,by=.(accepted,ambiguous,selected)])
print(head(loci))
write_precise(libraries,file.path(out,"hic_libraries.tsv"))
write_precise(trials,file.path(out,"hic_draws.tsv"))
write_precise(loci,file.path(out,"hic_loci.tsv"))

# 90a.2  Count the 25 bins before aggregating them ----------------------------
# Gaps 10 and 14 contain the engineered introns. The third core bin extends
# 209 bp past exon 12. Section 90b keeps only the first two core bins.
grid <- data.table(offset=0:24)
grid[,part:=fcase(offset %between% c(11L,13L),"core",offset %in% c(10L,14L),"gap",default="flank")]
print(grid)
map_counts <- function(i) {
    info <- libraries[i]
    h <- straw$HiCFile(info$path)
    sizes <- chrom_sizes(h)
    maps <- setNames(lapply(autosomes,function(chr) observed(h,chr)),autosomes)
    counts <- vector("list",nrow(loci))
    for (j in seq_len(nrow(loci))) {
        chr <- loci$chrom[j]
        start <- loci$block[j]
        values <- outside_ends(maps[[chr]],sizes[chr],start)
        counts[[j]] <- grid[,.(stage=info$stage,library=info$library,condition=info$condition,
                              locus=loci$locus[j],chrom=chr,bin_start=start+1000L*offset,part,ends=values)]
        if (j%%100L==0L) cat(info$stage,info$library,j,"blocks\n")
    }
    result <- rbindlist(counts)
    path <- file.path(bins,paste0(info$stage,"_",info$library,".tsv.gz"))
    write_precise(result,path)
    result
}
# Inspect a single library with map_counts(1L). Limit simultaneous readers
# on shared storage. Each reader opens its own map.
per_library <- parallel::mclapply(seq_len(nrow(libraries)),map_counts,mc.cores=workers,mc.preschedule=FALSE)
failed <- !vapply(per_library,is.data.frame,TRUE)
if (any(failed)) {print(libraries[failed]);print(per_library[[which(failed)[1]]]);stop("A map failed")}
all_bins <- rbindlist(per_library)
stopifnot(nrow(all_bins)==25*nrow(loci)*nrow(libraries))
print(all_bins[locus=="Bap1" & stage=="adult" & library=="mut_M1"])

# 90a.3  A null block must be covered in all six libraries at its age ---------
# Retain the unfiltered counts too. A deletion could produce empty bins
# at Bap1 itself, so the locus of interest is exempt.
coverage <- all_bins[,.(core=sum(ends[part=="core"]),flank=sum(ends[part=="flank"]),
                         core_bins_nonzero=sum(part=="core" & ends>0),
                         flank_bins_nonzero=sum(part=="flank" & ends>0)),
                     by=.(stage,library,condition,locus)]
coverage[,complete:=all(core_bins_nonzero==3 & flank_bins_nonzero==20),by=.(stage,locus)]
coverage[,eligible:=complete | locus=="Bap1"]
print(coverage[locus!="Bap1",.(blocks=uniqueN(locus)),by=.(stage,eligible)])
write_precise(coverage,file.path(out,"hic_counts.tsv.gz"))
write_precise(all_bins[locus=="Bap1"],file.path(out,"hic_bap1_bins.tsv"))
cat("Saved raw bins and stage-specific eligibility under",out,"\n")
