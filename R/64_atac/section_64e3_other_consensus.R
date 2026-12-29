# 64_atac/section_64e3_other_consensus.R
# Would any of the other replicate, width or overlap definitions reproduce the ATAC peaks?
# Unit    A BED interval after merging, with exact identity and containment tracked separately.
# Inputs  64e twelve input sets, 64b test positions and three laboratory Epi files.
# Outputs 64_atac/consensus/{extent.tsv.gz,trials.rds,exact_matches.tsv,epi_widths.tsv,
#         containment.tsv,containment_rows.tsv.gz}.
# From research/R in mariner_env run   Rscript 64_atac/section_64e3_other_consensus.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("64_atac/peak_intervals.R")
out <- "64_atac/consensus"
lab <- Sys.getenv("LAB_2","/data2/rs_256")
epi <- file.path(lab,"workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi")
peaks <- readRDS("64_atac/tables/peak_sets.rds")
reports <- readRDS("64_atac/tables/reports.rds")
standard <- paste0("chr",c(1:19,"X","Y"))
data.table::setDTthreads(1L)
full <- with(reports$full,data.frame(chr=Peak_Chr,start=Peak_Start,end=Peak_End))
summit <- with(reports$summit,data.frame(chr=seqnames,start,end))

# 1. Merging all peaks into their union extent counts a file that
# touches *any* part of the merged interval. Keep the supporting
# file count before applying a one-, two- or three-file minimum.
pool <- data.table::rbindlist(peaks,idcol="sample")
extent <- union_extent(pool,by_sample=TRUE)
u2 <- subset(extent,files>=2L,select=c(chr,start,end))
write_precise(extent,file.path(out,"extent.tsv.gz"))
levels <- do.call(rbind,lapply(1:3,function(k) {
  d <- subset(extent,files>=k)
  data.frame(minimum=k,n=nrow(d),autosomes=sum(grepl("^chr[0-9]+$",d$chr)),
             short=sum(d$end-d$start<150L))
}))
print(levels)
write_precise(levels,file.path(out,"extent_levels.tsv"))

# 2. By contrast, requiring coverage by two files at the same
# genomic position can yield intervals narrower than any peak.
# Rebuild control and mutant sets first and preserve the historical
# omission of Ctr2 as a separate control set.
control <- peaks[startsWith(names(peaks),"ctrl")]
mutant <- peaks[startsWith(names(peaks),"mut")]
common <- list(ctrl=shared_bases(control),without_ctrl2=shared_bases(control[names(control)!="ctrl2"]),
               mut=shared_bases(mutant))
separate <- rbind(common$ctrl,common$mut)
alternatives <- list(all_twelve=shared_bases(peaks),eleven=shared_bases(peaks[names(peaks)!="ctrl2"]),
  by_group_six=union_extent(separate),by_group_five=union_extent(rbind(common$without_ctrl2,common$mut)),
  extent=u2)
saveRDS(list(by_condition=common,candidates=alternatives),file.path(out,"trials.rds"))
match_table <- function(x,name) {
  key <- bed_key(x)
  shifted <- transform(full,start=start-1L)
  data.frame(definition=name,intervals=length(key),as_written=length(intersect(key,bed_key(full))),
     subtract_one=length(intersect(key,bed_key(shifted))))
}
exact <- do.call(rbind,Map(match_table,alternatives,names(alternatives)))
print(exact)
write_precise(exact,file.path(out,"exact_matches.tsv"))

# 3. The separately issued Epi intervals had a width rule. Vary
# the threshold and the chromosome set independently. Full coverage
# by a six-control interval can coexist with different boundaries.
study <- setNames(lapply(c("ctrl","mut","consensus"),function(name)
  read_bed(file.path(epi,paste0("ATAC_",name,".bed")))),c("ctrl","mut","consensus"))
epi_counts <- do.call(rbind,lapply(names(study),function(name) {
  x <- study[[name]]
  data.frame(file=name,rows=nrow(x),minimum=min(x$end-x$start),short=sum(x$end-x$start<150L))
}))
write_precise(epi_counts,file.path(out,"epi_files.tsv"))
within_one <- function(query,candidate) GenomicRanges::countOverlaps(
   bed_ranges(query),bed_ranges(candidate),type="within",ignore.strand=TRUE)>0L
comparisons <- list()
for (name in names(common)) {
  target <- study[[if (name=="mut") "mut" else "ctrl"]]
  for (width in c(0L,150L,200L)) {
    x <- common[[name]]
    x <- x[x$end-x$start>=width,]
    for (canonical in c(FALSE,TRUE)) {
      d <- if (canonical) subset(x,chr %in% standard) else x
      matched <- intersect(bed_key(d),bed_key(target))
      comparisons[[paste(name,width,canonical)]] <- data.frame(group=name,width,canonical,
        n=nrow(d),matched=length(matched),lab=nrow(target),contained=sum(within_one(target,d)))
    }
  }
}
epi_widths <- do.call(rbind,comparisons)
print(epi_widths)
write_precise(epi_widths,file.path(out,"epi_widths.tsv"))

# 4. The original containment comparison labelled its two-condition
# file a union but used the concatenated intervals *before* merging.
# Report both choices, then compare all eleven versus twelve files.
candidates <- list(extent=u2,any=extent,concatenated=separate,
   shared=alternatives$all_twelve,merged=alternatives$by_group_six,eleven=alternatives$eleven)
in_beds <- function(query,type) {
  support <- as.data.frame(lapply(candidates,function(x) within_one(query,x)))
  data.frame(type,query,support)
}
evidence <- rbind(in_beds(full,"full"),in_beds(summit,"summit"))
sizes <- aggregate(evidence[names(candidates)],list(type=evidence$type),sum)
print(sizes)
write_precise(sizes,file.path(out,"containment.tsv"))
write_precise(evidence,file.path(out,"containment_rows.tsv.gz"))
cat("Saved the exact and overlapping candidate intervals in",out,"\n")
