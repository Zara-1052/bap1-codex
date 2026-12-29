# 29_chromhmm/section_29ch04_matrix_contrasts.R
# How large is the recorded mutant effect in each version of the heatmap?
# Unit    one stored state matrix and one animal with a measured mean
# Inputs  29ch02 row and column profiles, 29ch01 sample and date assignments
# Outputs original and corrected matrix means, genotype contrasts, omissions and date effects
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch04_matrix_contrasts.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
means <- fread(file.path(out,"matrix_means.tsv"))
meta <- fread(file.path(out,"matrix_libraries.tsv"),colClasses=list(character=c("date","old_date")))
stopifnot(!anyDuplicated(means,by=c("matrix","label")),!anyDuplicated(meta,by=c("matrix","label")))
signals <- merge(meta,means[,.(matrix,label,window,centre)],by=c("matrix","label"))
stopifnot(nrow(signals)==nrow(meta),!anyNA(signals$window),!anyNA(signals$centre))
setorder(signals,matrix,position)

# 29ch04.1  Begin with both bivalent H2AK119ub heatmaps ----
# Animal means weight every stored row equally, including outlying
# contigs and repeated coverage of neighboring windows. Use the mean
# signal per animal before taking the ratio of genotype means.
bivalent <- signals[id=="S3" & mark=="H2AK119ub" & grepl("state3_",matrix)]
print(bivalent[,.(matrix,label,genotype,date,window,centre)])
contrast <- function(values,groups) log2(mean(values[groups=="mut"])/mean(values[groups=="ctrl"]))
print(bivalent[,.(whole=contrast(window,genotype),inner=contrast(centre,genotype)),by=matrix])

# 29ch04.2  Estimate within-date effects and omit each animal ----
# The subset built from the earlier labels has its own coverage.
# Its dates are conditional on those labels being correct. Preserve
# the historical number-based H3K27me3 assignments for comparison.
individual <- melt(signals,id.vars=c("matrix","rows","label","genotype","date","old_date","mark","id"),
        measure.vars=c("window","centre"),variable.name="region",value.name="value",variable.factor=FALSE)
pooled <- individual[,.(n_ctrl=sum(genotype=="ctrl"),n_mut=sum(genotype=="mut"),
                       lab_pooled=contrast(value,genotype)),by=.(matrix,rows,region)]
omissions <- individual[,{
    omitted <- vapply(seq_len(.N),function(j) contrast(value[-j],genotype[-j]),0)
    list(omitted=label,log2_change=omitted)
  },by=.(matrix,region)]
ranges <- omissions[,.(loo_min=min(log2_change),loo_max=max(log2_change)),by=.(matrix,region)]
write_precise(omissions,file.path(out,"matrix_omissions.tsv"))
versions <- list()
for (version in c("historical","corrected")) {
  column <- if (version=="historical") "old_date" else "date"
  records <- individual[,.(matched=uniqueN(genotype)==2L,log2_change=contrast(value,genotype)),
                  by=.(matrix,region,date_used=get(column))]
  setorder(records,matrix,region,date_used)
  dated <- records[matched==TRUE,.(lab_dated_mean=mean(log2_change),
       dated=paste(sprintf("%s:%+.4f",date_used,log2_change),collapse=";")),by=.(matrix,region)]
  result <- merge(merge(pooled,dated,by=c("matrix","region")),ranges,by=c("matrix","region"))
  versions[[version]] <- records
  write_precise(result,file.path(out,paste0("matrix_scale_",version,".tsv")))
}
both <- merge(versions$historical,versions$corrected,by=c("matrix","region","date_used"),
              suffixes=c("_initial","_current"),all=TRUE)
both[,delta:=log2_change_current-log2_change_initial]
print(both[abs(delta)>0,.(matrix,region,date_used,delta)])
write_precise(both,file.path(out,"matrix_dates.tsv"))
write_precise(signals,file.path(out,"matrix_assignments.tsv"))
cat("Saved pooled and date contrasts, including the earlier labels, in",out,"\n")
