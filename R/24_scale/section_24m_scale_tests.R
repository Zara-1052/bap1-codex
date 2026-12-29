# 24_scale/section_24m_scale_tests.R
# How much do registration, aggregation and mask edges change the offset?
# Unit: one plotting track and the collection of its best-matching library.
# Inputs: the 24a track totals, 24e4 native measurements and 24l matches.
# Outputs: tables/identity/ exact and single-precision totals, both date
# assignments and offset estimates under each set of included bins.
# Working directory: research/R
# Rscript 24_scale/section_24m_scale_tests.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
root <- "24_scale/tables"
out <- file.path(root,"identity")
marks <- c("ub","ac","me3","atac")
old <- fread(file.path(root,"track_totals.tsv"),integer64="double",
             colClasses=list(character=c("old_date","new_date")))
public <- fread("20_fragments/tables/public_metadata.tsv",colClasses=list(character="collection_date"))
native <- setNames(lapply(file.path(root,"trace",paste0("native_",marks,".rds")),readRDS),marks)

# 24m.1  Assign tracks from the 1 kb matches and recover each total ----
# The nonzero-readable percentile is a separate diagnostic. The actual
# lab rule retains zeros wherever another library in that mark is nonzero.
height_p99 <- function(x) {
  h <- x[,.(bins=sum(n)),by=score][order(score)]
  cumulative <- cumsum(h$bins)
  rank <- .99*(sum(h$bins)-1)+1
  lower <- h$score[findInterval(floor(rank)-1,cumulative)+1L]
  upper <- h$score[findInterval(floor(rank),cumulative)+1L]
  lower+(rank-floor(rank))*(upper-lower)
}
signal <- rbindlist(lapply(native,"[[","totals"))
info <- rbindlist(lapply(native,"[[","track"))
info[,key:=paste0(mark,"_",condition,replicate)]
lookup <- rbindlist(lapply(marks[1:3],function(k)
  fread(file.path(out,paste0("best_1kb_",k,".tsv")))))
info[,library:=lookup$best_library[match(key,lookup$track)]]
info[mark=="atac",library:=paste0("ATAC",condition,replicate)]
info[,date:=public$collection_date[match(library,public$public_name)]]
info[,sex:=public$sex[match(library,public$public_name)]]
stopifnot(!anyDuplicated(info$key),all(info$library==old$after[match(info$track,old$name)]))

# Compare the masked exact integral with the historical accumulated
# total. For the early BigWig API comparison use native run products.
autosomes <- signal[chr!="chrX",.(total_readable=sum(total_readable),total_all=sum(total_all),
   intervals_checked=sum(intervals_checked),nonaligned_ends=sum(n_offgrid_ends),
   exact_readable_total=sum(exact_readable_total),n_intervals=sum(n_intervals),
   T_nonN=sum(T_nonN),T_nonN25=sum(T_nonN25),T_all=sum(T_all),auto_all=sum(native_all)),by=track]
lab <- signal[,.(autoX_all=sum(native_all),mask_sum=sum(masked_native),
                  nonzero_bins=sum(nonzero)),by=track]
tab <- merge(merge(info[,.(track,key,mark,cond=condition,rep=replicate,library,date,sex,path)],autosomes,
                   by="track"),lab,by="track")
tab[,autoX_minus_mask:=autoX_all-mask_sum]
tab[,total_unreadable:=total_all-total_readable]
tab[,frac_unreadable:=total_unreadable/total_all]
nz <- rbindlist(lapply(native,"[[","nonzero_readable"))[,.(p99_nonzero_readable=height_p99(.SD)),by=track]
peaks <- rbindlist(lapply(native,"[[","percentile_input"))[,.(p99_all=height_p99(.SD),nbins_all=sum(n)),by=track]
tab <- merge(merge(tab,nz,by="track"),peaks,by="track")
tab[,numbering_matches:=library==old$before[match(track,old$name)]]
tab[,p99_half_open:=old$p99_labbins[match(track,old$name)]]
tab[,p99_change:=p99_all-p99_half_open]
tab[,emu32_total:=old$old_total[match(track,old$name)]]
tab[,emu64_total:=old$readable_total[match(track,old$name)]]
tab[,date_by_number:=old$old_date[match(track,old$name)]]
tab[,date_by_identity:=date]
tab[,precision_ratio:=emu32_total/exact_readable_total]
print(tab[,.(tracks=.N,max_p99_change=max(abs(p99_change)),
             largest_scale_error=max(abs(precision_ratio-1)),renumbered=sum(!numbering_matches)),by=mark])
write_precise(tab,file.path(out,"native_totals.tsv"))

# 24m.2  Keep collection weighting and genotype averaging separate ----
# Taking a mean of logs measures a geometric contrast. The original
# main comparison divides arithmetic means. Report both by date and
# pooled across animals to see the effect of the unequal date sizes.
date_estimates <- function(d,field,dating) {
  compare <- function(x,group) {
    c <- x[group=="ctrl"]
    m <- x[group=="mut"]
    list(n_ctrl=length(c),n_mut=length(m),
         offset_geometric=mean(log2(m))-mean(log2(c)),
         offset_arithmetic=log2(mean(m)/mean(c)))
  }
  x <- d[,.(unit=get(dating),cond,signal=get(field))]
  each <- x[,compare(signal,cond),by=unit]
  pooled <- x[,compare(signal,cond)][,unit:="pooled"]
  mean_date <- each[,.(unit="mean_of_dates",n_ctrl=NA_integer_,n_mut=NA_integer_,
                     offset_geometric=mean(offset_geometric),offset_arithmetic=mean(offset_arithmetic))]
  rbind(each,pooled,mean_date,use.names=TRUE)
}
methods <- c("total_readable","total_all","auto_all","autoX_all","autoX_minus_mask",
             "exact_readable_total","emu32_total","T_nonN","T_nonN25")
offsets <- list()
for (k in marks) {
  for (dating in c("date_by_identity","date_by_number")) {
    for (field in methods) {
      result <- date_estimates(tab[mark==k],field,dating)
      offsets[[paste(k,dating,field)]] <- cbind(mark=k,dating=dating,total=field,result)
    }
  }
}
all_estimates <- rbindlist(offsets)
print(all_estimates[dating=="date_by_identity" & unit=="mean_of_dates" &
                    total %in% c("total_readable","autoX_minus_mask","emu32_total")])
write_precise(all_estimates,file.path(out,"scale_estimates.tsv"))
reordered <- dcast(all_estimates[total=="exact_readable_total" & unit!="pooled"],
                   mark+unit~dating,value.var="offset_arithmetic")
reordered[,change:=date_by_identity-date_by_number]
print(reordered[change!=0])
write_precise(reordered,file.path(out,"reassignment_consequences.tsv"))
cat("Saved scale, weighting and registration checks in",out,"\n")
