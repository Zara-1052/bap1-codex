# 29_polycomb/section_29a7_consensus_support.R
# Do independent H3K27me3 and H3K27ac peak lists support each summit classification?
# Unit    a base of interval overlap, then an eligible H2AK119ub summit
# Inputs  29a3 eligibility, laboratory release BEDs, both DiffBind sample sheets and P56 peaks
# Outputs 29_polycomb/tables/support/ reconstructed peaks, source hashes and every support count
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29a7_consensus_support.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
out <- "29_polycomb/tables/support"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
lab <- Sys.getenv("LAB_2","/data2/rs_256")
sheets <- file.path(lab,"workdir/DPA/samplesheets")
source_beds <- file.path(lab,"workdir/Func_annotation_v2/subtracted_bedfiles")
files <- anchor_paths()
peaks <- readRDS("29_polycomb/tables/eligibility/summits.rds")
sites <- peaks[eligible==TRUE,.(landmark,chrom,center,direction,epi_ac,epi_me3,epi_me3_mut,held)]
points <- centered_region(sites,0L)
labels <- c(me3="K27me3",ac="K27ac")

# 29a7.1  Count files, not overlapping intervals from one file ----
# Sort the half-open BED segments and merge touching or overlapping
# pieces before counting support. Adjacent segments above the support
# threshold also form a single interval for the final 150 bp test.
joint_spans <- function(x) {
  x <- x[order(chrom,start,end)]
  x[,block:=cumsum(start>shift(cummax(end),fill=-1L)),by=chrom]
  x[,.(start=min(start),end=max(end)),by=.(chrom,block)][,.(chrom,start,end)]
}
shared_bases <- function(beds,required=2L) {
  x <- rbindlist(lapply(beds,joint_spans))
  endpoints <- rbind(x[,.(chrom,position=start,change=1L)],
                     x[,.(chrom,position=end,change=-1L)])
  steps <- endpoints[,.(change=sum(change)),by=.(chrom,position)][order(chrom,position)]
  steps[,support:=cumsum(change),by=chrom]
  steps[,after:=shift(position,type="lead"),by=chrom]
  stopifnot(all(steps$support>=0L),all(steps[is.na(after),support]==0L))
  spans <- joint_spans(steps[support>=required,.(chrom,start=position,end=after)])
  spans[end-start>=150L]
}

# 29a7.2  Reconstruct one genotype using two alternative sample sets ----
# Compare the released consensus to the sample sheet alone and with
# the September 2023 P56 library. Exact interval agreement is stronger
# than matching a single summit classification.
consensus <- function(mark,gt) {
  tag <- labels[[mark]]
  sheet_path <- file.path(sheets,paste0(tag,"samples_instance.csv"))
  sheet <- fread(sheet_path)
  paths <- sheet[Condition==gt,Peaks]
  extra <- list.files(source_beds,pattern=paste0("^230927.*_",gt,"_H3",tag,"_.*stringent.*bed$"),
                      full.names=TRUE)
  stopifnot(length(paths)==if (mark=="me3") 4L else 5L,length(extra)==1L,
            !anyDuplicated(c(paths,extra)),all(file.exists(paths)))
  beds <- lapply(paths,read_intervals)
  p56 <- read_intervals(extra)
  name <- paste0("epi_",mark,if (gt=="mut") "_mut" else "")
  reference <- read_intervals(files[name])
  flags <- touching(points,reference)>0L
  if (name %in% names(sites)) stopifnot(all(flags==sites[[name]]))
  support <- rowSums(vapply(beds,function(b) touching(points,b)>0L,logical(nrow(points))))
  additional <- touching(points,p56)>0L
  sources <- list(samplesheet=beds,including_P56=c(beds,list(p56)))
  comparisons <- disagreements <- rebuilt <- list()
  for (version in names(sources)) {
    regions <- shared_bases(sources[[version]])
    regions[,in_original:=!is.na(reference[regions,on=coordinates,which=TRUE])]
    hits <- touching(points,regions)>0L
    if (version=="samplesheet") primary <- hits
    rebuilt[[version]] <- regions
    comparisons[[version]] <- data.table(mark,genotype=gt,source=version,nfiles=length(sources[[version]]),
       n_original=nrow(reference),n_rebuilt=nrow(regions),n_exact=sum(regions$in_original),
       n_summits=nrow(points),n_disagree=sum(flags!=hits),support_below_two=sum(flags & support<2L))
    disagreements[[version]] <- data.table(sites[,.(landmark,chrom,center)],released=flags,
                         reconstructed=hits,support,additional)[released!=reconstructed]
  }
  signal <- data.table(support,extra=additional,rebuild=primary)
  setnames(signal,paste(tag,gt,names(signal),sep="_"))
  list(signal=signal,summary=rbindlist(comparisons),sources=c(sheet_path,paths,extra),
       regions=rbindlist(rebuilt,idcol="version"),differences=rbindlist(disagreements,idcol="version"))
}
control_me3 <- consensus("me3","ctrl")
print(control_me3$summary)
print(head(control_me3$differences))

# 29a7.3  Preserve individual failures and every measured summit ----
results <- list(me3_ctrl=control_me3,me3_mut=consensus("me3","mut"),
                ac_ctrl=consensus("ac","ctrl"),ac_mut=consensus("ac","mut"))
coverage <- rbindlist(lapply(results,"[[","summary"))
all_sites <- do.call(cbind,c(list(sites),unname(lapply(results,"[[","signal"))))
sources <- sort(unique(unlist(lapply(results,"[[","sources"))))
receipts <- data.table(path=sources,size=file.size(sources),sha256=fingerprint(sources))
reconstructed <- rbindlist(lapply(results,"[[","regions"),idcol="panel")
discordance <- rbindlist(lapply(results,"[[","differences"),idcol="panel")
print(coverage)
write_precise(coverage,file.path(out,"consensus_coverage.tsv"))
write_precise(all_sites,file.path(out,"consensus_sites.tsv.gz"))
write_precise(receipts,file.path(out,"consensus_sources.tsv"))
write_precise(reconstructed,file.path(out,"reconstructed_peaks.tsv.gz"))
write_precise(discordance,file.path(out,"unmatched_summits.tsv"))
cat("Saved both reconstructions and exact disagreements in",out,"\n")
