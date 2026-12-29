# 92_provenance/section_92q6_library_dates.R
# Do dates, pair totals and alignment records support a unique library assignment?
# Unit  one public accession, laboratory aligner log or candidate track copy
# Inputs  public metadata from 20a, Bowtie2 logs, 92p counts and IgG BigWig paths
# Outputs  92_provenance/tables/markers/{chronology,igg_candidates,july_pairing,
#          z_pairing,overlap_ratios,coverage_pairs}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92q6_library_dates.R

source("92_provenance/region_markers.R")
out <- "92_provenance/tables/markers"
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses=list(character="collection_date"))
directory <- "/data/rs_256/workdir/logs"
older <- "/media/rs_256/pearson_corr"
current <- "/media/rs_256/anjali_tests/pearson_corr"
markers <- fread(file.path(out,"bam_counts.tsv"))
selected <- fread(file.path(out,"overlaps.tsv"))
sam <- "/data2/codex/work/environments/mariner_env/bin/samtools"

# 92q6.1  The file timestamp dates a copy, not a tissue collection --------
# The additional parent-directory copy is present for one IgG track
# only. The two full files in the earlier subdirectory predate every
# public collection in this registry.
paths <- c(file.path(current,paste0("IgG_aligned_reads_",c("ctrl","mut"),".bw")),
           file.path(older,paste0("IgG_aligned_reads_",c("ctrl","mut"),".bw")))
chronology <- data.table(file=paths,available=file.exists(paths),bytes=file.size(paths))
chronology[,`:=`(MiB=bytes/2^20,mtime_utc=format(file.mtime(file),tz="UTC",format="%F %T"),
          earliest_collection=min(public$collection_date))]
chronology[available==TRUE,md5:=unname(tools::md5sum(file))]
print(chronology[,.(file,available,MiB,mtime_utc)])
write_precise(chronology,file.path(out,"chronology.tsv"))
filename <- list.files(directory,"[.]bowtie2$",full.names=TRUE)
bap1 <- filename[grepl("bap1",basename(filename),ignore.case=TRUE)]
oldest <- data.table(log=basename(bap1),mtime=format(file.mtime(bap1),tz="UTC",format="%F %T"))
write_precise(oldest[order(mtime)],file.path(out,"first_bap1.tsv"))
print(oldest[order(mtime)][1:5])

# 92q6.2  Test the two young-control candidates ---------------------------
# Concordant pairs include both unique and multiple alignments. The
# overall alignment rate instead counts individual mates. Halving that
# record total gives the equivalent count displayed in the earlier note.
summary_row <- function(file) {
    x <- readLines(file,warn=FALSE)
    count <- function(line) as.numeric(sub(" .*","",trimws(x[line])))
    input <- count(1L)
    concordant <- count(4L)+count(5L)
    unmapped <- grep("aligned 0 times$",x)
    stopifnot(length(unmapped)==1L,concordant+count(3L)==input)
    data.table(file=basename(file),input,concordant,rate_pct=as.numeric(sub("%.*","",tail(x,1L))),
          aligned_pair_equivalents=input-count(unmapped)/2,
          timestamp=format(file.mtime(file),tz="UTC",format="%F %T"))
}
old <- filename[grepl("^merged_2211(21|29)_index_(47|48|7)_.*IgG",basename(filename))]
candidates <- rbindlist(lapply(old,summary_row))
candidates[,relative_depth:=concordant/concordant[grepl("index_47_",file)]]
print(candidates)
write_precise(candidates,file.path(out,"igg_candidates.tsv"))

# 92q6.3  Keep the July crosswalk separate from the control phenotype ------
# The public spot counts precede processing. Similarity to the number
# entering Bowtie2 is suggestive. It cannot identify individual animals.
july <- filename[grepl("^240725-index-[0-9]+-BAP1-P51-ctrl-",basename(filename))]
comparison <- rbindlist(lapply(july,summary_row))
comparison[,mark:=sub(".*ctrl-[0-9]+-([^_]+)_.*","\\1",file)]
controls <- public[collection_date=="2024-07-25" & grepl("Ctrl",public_name),
             .(public_name,run_accession,spots,mark=sub("(Late)?Ctrl[0-9]+$","",public_name))]
joined <- merge(comparison,controls,by="mark",allow.cartesian=TRUE)
joined[,lab_over_public:=input/spots]
print(joined[,.(public_name,file,lab_over_public)])
write_precise(joined,file.path(out,"july_pairing.tsv"))
z <- markers[assay=="H2AZ" & genotype=="ctrl" & replicate %in% c(1L,5L)]
z[,paired_inputs:=indexed_records/2]
z_candidates <- rbindlist(lapply(filename[grepl("^(240725-index-17-|250401_index_11_).*H2AZ_",basename(filename))],summary_row))
identity <- merge(z,z_candidates,by.x="paired_inputs",by.y="input",all=TRUE)
print(identity[,.(bam,file,paired_inputs)])
write_precise(identity,file.path(out,"z_pairing.tsv"))

# 92q6.4  Recover the hand-calculated ratios in the alternate footprint ----
# MAPQ-30, coordinate-unique fragments overlapping a flank can differ
# from those with a midpoint in that flank.
selected[,flank_ratio:=deletion_ratio(bap1_del,bap1_flank)]
print(selected[filter=="q30u" & assay=="H2AK119ubLate",
        .(min=min(flank_ratio),max=max(flank_ratio)),by=group])
write_precise(selected,file.path(out,"overlap_ratios.tsv"))

# The independent BAM log printed one-based region strings equal to
# the earlier zero-based starts. Test the effect of including that extra
# base in each window, both on all records and proper pairs.
limits <- sites[chrom=="chr14"]
probe <- markers[assay=="H2AZ" & genotype=="ctrl" & replicate %in% c(1L,5L)]
reads <- rbindlist(lapply(probe$bam,function(name) {
    file <- file.path("/data/rs_256/workdir/aligned.aug10/H2AZ_ctrl_late_sorted",name)
    rbindlist(lapply(c(0L,1L),function(delta) {
       windows <- paste0(limits$chrom,":",limits$start+delta,"-",limits$end)
       count <- function(window,flags) as.integer(system2(sam,shQuote(c("view","-c",flags,file,window)),stdout=TRUE))
       data.table(bam=name,added_to_start=delta,region=limits$region,window=windows,
                  all=vapply(windows,count,integer(1),flags=NULL),
                  q30=vapply(windows,count,integer(1),flags=c("-q","30","-f","2")))
    }))
}))
print(reads)
write_precise(reads,file.path(out,"coverage_pairs.tsv"))
cat("Saved date and pair diagnostics in",out,"\n")
