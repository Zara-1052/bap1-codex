# 24_offsets/section_24r_audit_tracks.R
# Do replicate tracks in a putative lab run share the same upper percentile?
# Unit is a 50 bp bin, then one track on a given run's nonzero bin set.
# Inputs are the 24p registrations, the original BigWigs and the 24q masks.
# Outputs are tables/measurements/<set>.tsv, its per-chromosome totals
# and, where the previous layer exists, the plotted-to-base ratios.
# Working directory is research/R
# Rscript 24_offsets/section_24r_audit_tracks.R

library(data.table)
setDTthreads(1L)
source("24_offsets/height_distributions.R")
root <- "24_offsets/tables"
mask_dir <- file.path(root,"mask")
out <- file.path(root,"measurements")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
catalogs <- c("sets.tsv","sets_joint.tsv","sets_proxy.tsv")
catalog <- rbindlist(lapply(file.path(root,catalogs),fread,colClasses="character",na.strings="NA"))
chromosomes <- c(mouse_autosomes,"chrX")
chosen <- unique(catalog$set_id)
# To inspect or recompute only a changed membership, set this environment
# variable to one or more comma-separated set IDs before the section.
requested <- Sys.getenv("BAP1_OFFSET_GROUPS")
if (nzchar(requested)) chosen <- strsplit(requested,",",fixed=TRUE)[[1L]]
stopifnot(length(chosen)>0L,all(chosen %in% catalog$set_id))

# 24r.1  Inspect the bins in the first chromosome of one run ----
# A library contributes a zero whenever another library has a positive
# height in that bin. Calculate the percentile on the jointly retained
# bins, separately in the original and normalized signal layers.
first <- catalog[set_id==chosen[1L]]
example <- chromosome_measurements(first,"chr1",mask_dir)
print(example$totals)
print(head(example$plotted[[1L]][order(-bins)]))
cat(first$track[1L],"chr1-only p99",quantiles(example$plotted[[1L]],.99),"\n")

# 24r.2  Combine exact height counts before taking a percentile ----
# The lab calculation uses the quantile of all passing bins, so
# chromosomes with more measurable signal contribute more observations.
for (id in chosen) {
  info <- catalog[set_id==id]
  stopifnot(!anyDuplicated(info$track),!anyDuplicated(info$path))
  pieces <- list()
  for (chr in chromosomes) {
    block <- if (id==chosen[1L] && chr=="chr1") example else chromosome_measurements(info,chr,mask_dir)
    pieces[[chr]] <- block
    cat(format(Sys.time()),id,chr,block$totals$n_bins_kept[1L],"bins in plotted set\n")
  }
  totals <- rbindlist(lapply(pieces,"[[","totals"))
  totals[,set_id:=id]
  write_precise(totals,file.path(out,paste0(id,".chromosomes.tsv")))
  distributions <- list()
  layers <- if (all(info$base_path!="")) c("plotted","base") else "plotted"
  for (layer in layers) {
    per_library <- copy(info[,.(set_id,track,condition,batch,batch_sensitivity,role)])
    per_library[,which:=layer]
    per_library[,path:=if (layer=="plotted") info$path else info$base_path]
    per_library[,p99_lab_rule:=vapply(seq_len(nrow(info)),function(i) {
      full <- rbindlist(lapply(pieces,function(x)x[[layer]][[i]]))
      quantiles(full,.99)
    },numeric(1L))]
    by_track <- totals[which==layer,.(n_bins_kept=sum(n_bins_kept),T_read=sum(T_read),
                T_nonN=sum(T_nonN),T_auto=sum(T_auto),T_read_nomask=sum(T_read_nomask)),by=track]
    stopifnot(uniqueN(by_track$n_bins_kept)==1L)
    distributions[[layer]] <- merge(per_library,by_track,by="track",sort=FALSE)
  }
  result <- rbindlist(distributions)
  setcolorder(result,c("set_id","track"))
  write_precise(result,file.path(out,paste0(id,".tsv")))
  print(result[,.(set_id,track,which,p99_lab_rule,T_read)])

  # 24r.3  Estimate scaling only where the denominator is large enough ----
  if ("base" %in% layers) {
    ratios <- rbindlist(lapply(seq_len(nrow(info)),function(i) {
      hist <- rbindlist(lapply(pieces[mouse_autosomes],function(x)x$ratios[[i]]))
      q <- quantiles(hist,c(.5,.001,.999))
      data.table(set_id=id,track=info$track[i],n_bins_base_ge1=sum(hist$bins),
                 ratio_median=q[1L],ratio_p001=q[2L],ratio_p999=q[3L])
    }))
    write_precise(ratios,file.path(out,paste0(id,".ratio.tsv")))
  }
  cat("Saved",id,"in",out,"\n")
}

