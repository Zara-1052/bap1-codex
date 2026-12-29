# 29_parmar_method/section_29pm06_sheet_coordinates.R
# Do the published early and late comparisons use different peak sets?
# Unit    one submitted S3 row or S2 exclusion interval
# Inputs  29no01, retained S3 workbook, both lab late BEDs and the normalization mask
# Outputs four S3 sheets, every coordinate assignment and the S2 mask comparison
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm06_sheet_coordinates.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_parmar_method/tables"
source("29_coding/gene_regions.R")
workbook <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),
                 "retained/polycomb/parmar/pgen.1011843.s003.xlsx")
subtracted <- "/data2/rs_256/workdir/DPA/consensus_peaksets/220310index29H3K27me3LatePeakRegions_subtracted.bed"
mask_path <- "/media/rs_256/normalization/master_files/manual.mask.ultimate.bed"
dest <- file.path(out,"S3")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
panels <- c(early="3B early peak regions",late="3B late peak regions",figure="3D",supplement="S5B")
sheets <- list()
headers <- list()

# 29pm06.1  Preserve the original cell values and row order ----
# Only the early 3B sheet calls its first column Coordinates, plural.
# The first audit attempt stopped on that difference. Keep the workbook
# headings alongside the normalized names used in the crosswalk.
for (id in names(panels)) {
  raw <- as.data.table(readxl::read_excel(workbook,sheet=panels[[id]],.name_repair="minimal"))
  headers[[id]] <- data.table(sheet=panels[[id]],column=seq_along(raw),header=names(raw))
  stopifnot(names(raw)[1L] %in% c("Coordinate","Coordinates"))
  setnames(raw,1L,"Coordinate")
  d <- raw[!is.na(Coordinate)]
  if (anyDuplicated(d$Coordinate)) {
    print(head(d[duplicated(Coordinate)]))
    stop("Ambiguous sheet coordinate in ",id)
  }
  sheets[[id]] <- d
  cat(id,nrow(raw),"rows,",nrow(d),"coordinates\n")
  write_precise(d,file.path(dest,paste0(id,".tsv.gz")))
}
write_precise(rbindlist(headers),file.path(dest,"headers.tsv"))
saveRDS(sheets,file.path(dest,"submitted.rds"))
figure <- sheets$figure
supplement <- sheets$supplement
matches <- rbindlist(lapply(names(sheets),function(id) {
  target <- sheets[[id]]$Coordinate
  index <- match(figure$Coordinate,target)
  data.table(sheet=id,n_sheet=length(target),same_first_rows=identical(index,seq_along(index)),
             shared=sum(!is.na(index)))
}))
print(matches)
stopifnot(identical(figure$Coordinate,sheets$late$Coordinate))
only_supplement <- supplement[!Coordinate %in% figure$Coordinate]
print(only_supplement)
write_precise(matches,file.path(dest,"sheet_matches.tsv"))
write_precise(only_supplement,file.path(dest,"supplement_only.tsv"))

# 29pm06.2  Test the BED start and the one-based first base separately ----
# For a zero-based interval [s,e), its closed coordinate string begins
# at s+1 and still ends at e. Do the workbooks use that convention?
late <- fread(file.path(out,"regions.tsv.gz"))[set=="me3late",.(chrom,start,end)]
beds <- list(full=late,subtracted=read_intervals(subtracted))
assignments <- list()
for (name in names(beds)) {
  bed <- beds[[name]]
  for (offset in 0:1) {
    keys <- paste0(bed$chrom,":",bed$start+offset,"-",bed$end)
    stopifnot(!anyDuplicated(keys))
    for (panel in names(sheets)) {
      coords <- sheets[[panel]]$Coordinate
      assignments[[paste(name,offset,panel)]] <- data.table(bed=name,shift=offset,sheet=panel,
          row=seq_along(coords),Coordinate=coords,n_bed=length(keys),bed_row=match(coords,keys))
    }
  }
}
crosswalk <- rbindlist(assignments)
totals <- crosswalk[,.(n_sheet=.N,n_bed=unique(n_bed),shared=sum(!is.na(bed_row))),by=.(bed,shift,sheet)]
print(totals)
write_precise(crosswalk,file.path(dest,"coordinates.tsv.gz"))
write_precise(totals,file.path(dest,"coordinate_counts.tsv"))

# 29pm06.3  Is absence an exact mismatch or complete lack of overlap? ----
# The normalization mask differs from the exclusion file used for
# summit selection in 29no01. Count all S2 rows, including the two
# duplicate entries on chrM. A partial overlap matters for these totals.
s2 <- fread("29_normal_reference/tables/parmar_mask.tsv")
mask <- read_intervals(mask_path)
coords <- c("chrom","start","end")
as_ranges <- function(x) GenomicRanges::GRanges(x$chrom,IRanges::IRanges(x$start+1L,x$end))
query <- as_ranges(s2)
target <- GenomicRanges::reduce(as_ranges(mask))
hits <- suppressWarnings(GenomicRanges::findOverlaps(query,target))
shared <- data.table(i=S4Vectors::queryHits(hits),j=S4Vectors::subjectHits(hits))
shared[,bases:=pmin(s2$end[i],IRanges::end(target)[j])-pmax(s2$start[i],IRanges::start(target)[j]-1L)]
s2[,c("source_row","overlap_bp"):=list(.I,0L)]
s2[shared[,.(overlap=sum(bases)),by=i],on=.(source_row=i),overlap_bp:=i.overlap]
s2[,identical_mask:=!is.na(mask[s2,on=coords,which=TRUE])]
s2[,main:=chrom %in% c(paste0("chr",1:19),"chrX")]
s2[,duplicate:=duplicated(.SD),.SDcols=coords]
print(s2[,.(rows=.N,bp=sum(end-start),duplicates=sum(duplicate)),by=.(main,identical_mask,overlap=overlap_bp>0)])
print(s2[!identical_mask & overlap_bp>0])
print(mask[!s2,on=coords])
stopifnot(nrow(mask[!s2,on=coords])==0L)
write_precise(s2,file.path(out,"mask_alignment.tsv"))
cat("Saved every worksheet row and exclusion interval in",out,"\n")
