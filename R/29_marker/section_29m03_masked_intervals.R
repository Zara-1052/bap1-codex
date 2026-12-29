# 29_marker/section_29m03_masked_intervals.R
# Are the remaining peaks absent because they overlap an exclusion interval?
# Unit    One autosomal candidate peak and the whole region it might touch.
# Inputs  29m01 roster, 29m02 closest rosters and coverage, five masks from 29c04.
# Outputs 29_marker/tables/marker_interval*, marker_extra_intervals.tsv.gz and
#         marker_harmonized.tsv.gz with the preliminary 150 bp definition.
# From research/R in mariner_env run
# Rscript 29_marker/section_29m03_masked_intervals.R

library(data.table)
setDTthreads(1L)
source("29_marker/peak_support.R")
out <- "29_marker/tables"
prior <- fread(file.path(out,"marker_reconstruction_best.tsv"))
regions <- fread(file.path(out,"marker_regions_checked.tsv.gz"),na.strings="NA")
roster <- fread(file.path(out,"peak_roster.tsv"))
files <- fread(file.path(out,"marker_region_sources.tsv"))
masks <- readRDS("29_coding/tables/masks.rds")
stopifnot(all(fingerprint(files$path)==files$sha))

# 29m03.1  Check the entire closest peak set before filtering ----
# Each mask excludes a whole peak if it touches one or more bases.
# Keep the unfiltered extras so we can inspect the first missing peak,
# then compare each exclusion to the exact original endpoints.
inspect_extras <- function(panel,grid,choice,tag,gt,masks) {
  selected <- as.integer(strsplit(choice$selection,",",fixed=TRUE)[[1L]])
  candidate <- supported_peaks(grid,selected,choice$threshold)
  archive <- panel$archived[chrom %in% autos]
  candidate[,archive:=posted(candidate,archive)]
  stopifnot(sum(candidate$archive)==nrow(archive))
  candidate[,mark:=tag]
  candidate[,condition:=gt]
  candidate[,width:=end-start]
  for (label in names(masks)) candidate[,(label):=touching(candidate,masks[[label]])>0L]
  # An unrestricted union permits 1 bp. The first shared-peak procedure
  # had required at least 150 bp before considering these masks.
  cutoff <- if (choice$threshold==1L) 1L else 150L
  candidate[,eligible:=width>=cutoff]
  mask_calls <- candidate[,names(masks),with=FALSE]
  mask_calls[,any:=rowSums(mask_calls)>0L]
  diagnostics <- rbindlist(lapply(names(mask_calls),function(label) {
    rejected <- mask_calls[[label]]
    candidate[,.(mark=tag,condition=gt,rule=label,minimum=cutoff,n0=.N,
      n=sum(eligible),reported=sum(archive),reported_in_mask=sum(eligible & archive & rejected),
      added_in_mask=sum(eligible & !archive & rejected),added_anywhere=sum(eligible & !archive),
      missed=sum(!eligible & archive),unreported_retained=sum(eligible & !archive & !rejected))]
  }))
  stored <- candidate[archive==TRUE]
  extras <- candidate[archive==FALSE]
  bounds <- range(stored$width)
  sizes <- data.table(mark=tag,condition=gt,selected_reps=paste(panel$records$Replicate[selected],collapse=","),
    threshold=choice$threshold,archived=nrow(stored),rebuilt=nrow(candidate),outside=nrow(extras),
    archived_min=bounds[1L],archived_max=bounds[2L],extra_min=min(extras$width),
    extra_median=median(as.numeric(extras$width)),extra_max=max(extras$width),
    middle_extra=sum(between(extras$width,bounds[1L],bounds[2L])))
  list(extras=extras,diagnostics=diagnostics,sizes=sizes)
}

# 29m03.2  Keep a common 150 bp sensitivity separate from the archived fit ----
# This version uses all libraries in each sheet, at least two covering
# every base and no exclusion masks. The next section applies 200 bp
# plus two exclusions. Each version uses the same RefSeq denominator.
details <- list()
for (tag in names(mark_files)) for (gt in genotypes) {
  panel <- read_panel(roster,tag,gt)
  grid <- membership_grid(panel$libraries)
  chosen <- prior[mark==tag & condition==gt][1L]
  stopifnot(chosen$missed==0L)
  details[[paste(tag,gt)]] <- inspect_extras(panel,grid,chosen,tag,gt,masks)
  peaks <- supported_peaks(grid,seq_len(nrow(panel$records)),2L,150L)
  prefix <- paste("same",tag,gt,sep="_")
  regions <- cbind(regions,covered_loci(regions,peaks,prefix))
  if (tag=="ub") stopifnot(all(regions[[paste0(prefix,"_bp")]]==regions[[paste0("ub6_",gt,"_bp")]]))
}
for (gt in genotypes) {
  fields <- paste("same",c("adult","ac","ub"),gt,sep="_")
  regions <- cbind(regions,three_marks(regions,paste0("same_",gt),fields))
}
sizes <- rbindlist(lapply(details,"[[","sizes"))
diagnostics <- rbindlist(lapply(details,"[[","diagnostics"))
extras <- rbindlist(lapply(details,"[[","extras"))
print(sizes[,.(mark,condition,selected_reps,threshold,archived,rebuilt,extra_median)])
print(head(extras[mark=="ub" & condition=="ctrl"]))
print(diagnostics[rule %in% c("gap","cre_mask")])
write_precise(sizes,file.path(out,"marker_interval_sizes.tsv"))
write_precise(diagnostics,file.path(out,"marker_interval_masks.tsv"))
write_precise(extras,file.path(out,"marker_extra_intervals.tsv.gz"))
write_precise(regions,file.path(out,"marker_harmonized.tsv.gz"))
cat("Saved all",nrow(extras),"unreported peaks before masks and width limits in",out,"\n")
