# 92_provenance/section_92p2_read_markers.R
# Do the H2A.Z family BAMs show a similar Atoh1 excess or loss within Bap1?
# Unit  one alignment overlapping a marker region in an adult laboratory BAM
# Inputs  indexed laboratory H2A.Z, acetylated H2A.Z and ubiquitylated H2A.Z libraries
# Outputs  92_provenance/tables/markers/{bam_counts,bam_regions,bam_files}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92p2_read_markers.R

source("92_provenance/region_markers.R")
source("shared/intervals.R")
suppressPackageStartupMessages(library(Rsamtools))
out <- "92_provenance/tables/markers"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
base <- "/data/rs_256/workdir/aligned.aug10"
folders <- file.path(base,paste0("H2AZ_",c("ctrl","mut"),"_late_sorted"))
paths <- unlist(lapply(c(folders,paste0(folders,"_2")),function(d)
        list.files(d,"^sorted_H2AZ.*_late_aligned_reads[.]bam$",full.names=TRUE)))
files <- data.table(path=paths,bam=basename(paths),indexed=file.exists(paste0(paths,".bai")))
files[,`:=`(assay=sub("^sorted_([^_]+)_.*","\\1",bam),genotype=ifelse(grepl("_mut_",bam),"mut","ctrl"),
         replicate=as.integer(sub(".*_([0-9]+)_late_.*","\\1",bam)))]
print(files[,.N,by=.(assay,genotype,indexed)])
write_precise(files,file.path(out,"bam_files.tsv"))
used <- files[indexed==TRUE & dirname(path) %in% folders]
stopifnot(!anyDuplicated(used$bam))
limits <- as_bed_ranges(sites)
names(limits) <- sites$region

# 92p2.1  Keep read overlap distinct from fragment midpoint placement ----
# The archived samtools test required proper-pair flag 2 and MAPQ ≥30.
# A pair can contribute both mates. Use the same starts converted to
# one-based inclusive ranges and retain the counts before both filters.
measure <- function(path) {
    regions <- ScanBamParam(which=limits,what=c("flag","mapq"))
    obs <- scanBam(path,param=regions)
    stopifnot(length(obs)==nrow(sites))
    n <- rbindlist(lapply(seq_along(obs),function(i) {
        r <- obs[[i]]
        data.table(region=sites$region[i],bp=sites$bp[i],all_reads=length(r$flag),
               proper=sum(bitwAnd(r$flag,2L)!=0L),
               kept=sum(bitwAnd(r$flag,2L)!=0L & r$mapq>=30L))
    }))
    y <- idxstatsBam(path)
    n[,`:=`(bam=basename(path),indexed_records=sum(as.numeric(y$mapped)+as.numeric(y$unmapped)))]
    n
}
detail <- rbindlist(lapply(used$path,measure))
detail[used,on="bam",`:=`(assay=i.assay,genotype=i.genotype,replicate=i.replicate)]
write_precise(detail,file.path(out,"bam_regions.tsv"))

# 92p2.2  Combine exact flanks before taking a ratio ---------------------
counts <- detail[,.(fp=kept[region=="footprint"],bg=sum(kept[startsWith(region,"near_")]),
             bap1_del=kept[region=="deleted"],bap1_flank=sum(kept[region %in% c("left","right")]),
             all_reads_del=all_reads[region=="deleted"],all_flank=sum(all_reads[region %in% c("left","right")]),
             indexed_records=indexed_records[1]),by=.(bam,assay,genotype,replicate)]
counts[,`:=`(fp_ratio=narrow_ratio(fp,bg),bap1_ratio=deletion_ratio(bap1_del,bap1_flank))]
print(counts[assay=="H2AZ",.(genotype,replicate,fp_ratio,bap1_del,bap1_flank,bap1_ratio,all_reads_del,all_flank)])
write_precise(counts,file.path(out,"bam_counts.tsv"))
cat("Saved",nrow(counts),"indexed BAM results under",out,"\n")
