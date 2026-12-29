# 26_background/section_26c_quiet_maps.R
# Is variation within quiet chromatin shared across antibodies and dates?
# Unit: a date-paired log2 contrast in one 1 Mb genomic window.
# Inputs: 26a fragment tallies and genomic masks, 22d assay labels.
# Outputs: tables/maps/ dated, mean and intergenic or genic maps, shift
# terms, matched window sets, controls and correlation statistics.
# Working directory: research/R
# Rscript 26_background/section_26c_quiet_maps.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
folder <- "26_background/tables/windows"
out <- "26_background/tables/maps"
dir.create(out,showWarnings=FALSE)
registry <- fread("22_ubiquitin/tables/library_key.tsv",colClasses=list(character="date"))[input=="public"]
areas <- fread(file.path(folder,"territory.tsv"))
minimum_bp <- 200000L
long_names <- c(ub="H2AK119ubLate",ac="H3K27acLate",me1="H3K27me1Late",k4="H3K4me3")
windows <- rbindlist(lapply(file.path(folder,paste0(registry$srr,".rds")),readRDS))
stopifnot(!anyDuplicated(windows,by=c("chrom","mb","srr")))
sample <- registry[match(windows$srr,srr)]
windows[,c("mark","date","genotype"):=list(sample$mark,sample$date,sample$genotype)]
windows[,depth:=sum(readable),by=srr]
sets <- registry[,.(n_mut_libs=sum(genotype=="mut"),n_ctrl_libs=sum(genotype=="ctrl"),
                    libraries=paste(name,collapse=",")),by=.(mark,date)]
sets[,complete:=n_mut_libs>0 & n_ctrl_libs>0]
print(sets[,.(mark,date,n_ctrl_libs,n_mut_libs,complete)])
write_precise(sets,file.path(out,"eligible_dates.tsv"))
z <- merge(windows,sets[complete==TRUE,!c("libraries")],by=c("mark","date"))

# 26c.1  Pool within date and subtract the class-wide change ----
# For H2AK119ub ask whether a location gains or loses share relative
# to the rest of quiet chromatin on that same date. Add half a fragment
# in a single window only. Empty quiet windows do not enter correlations.
date_map <- function(d) {
  x <- d[,.(m=sum(n[genotype=="mut"]),c=sum(n[genotype=="ctrl"]),
            dm=sum(depth[genotype=="mut"]),dc=sum(depth[genotype=="ctrl"])),by=.(chrom,mb)]
  stopifnot(uniqueN(x$dm)==1L,uniqueN(x$dc)==1L)
  shift <- log2((sum(x$m)/x$dm[1L])/(sum(x$c)/x$dc[1L]))
  x[,lr:=log2(((m+.5)/dm)/((c+.5)/dc))-shift]
  x[,global_shift:=shift]
  x
}
first <- z[mark=="ub" & date==min(date[mark=="ub"])]
print(head(date_map(first)))
maps <- z[,date_map(.SD),by=.(mark,date,n_mut_libs,n_ctrl_libs)]
maps <- merge(maps,areas[,.(chrom,mb,quiet_bp)],by=c("chrom","mb"))
maps[,mark:=unname(long_names[mark])]
write_precise(unique(maps[,.(mark,date,dm,dc,global_shift)]),file.path(out,"date_totals.tsv"))
maps[,c("dm","dc","global_shift"):=NULL]
write_precise(maps,file.path(out,"regional_maps_1mb_by_date.tsv.gz"))
filtered <- maps[quiet_bp>=minimum_bp]
by_mark <- filtered[,.(lr=mean(lr)),by=.(mark,chrom,mb)]
wide <- dcast(by_mark,chrom+mb~mark,value.var="lr")
write_precise(wide,file.path(out,"regional_maps_1mb_mean.tsv.gz"))

# 26c.2  Test reproducibility within marks and shared variation between marks ----
# Distinct preparations can share a date. Compare those separately from
# the equal-date-weighted averages. Use windows with both measurements.
correlations <- function(a,b,kind,label1,label2) {
  paired <- merge(a[,.(chrom,mb,x=lr)],b[,.(chrom,mb,y=lr)],by=c("chrom","mb"))
  stopifnot(!anyDuplicated(paired,by=c("chrom","mb")))
  paired <- paired[is.finite(x) & is.finite(y)]
  data.table(kind=kind,a=label1,b=label2,n_bins=nrow(paired),pearson=cor(paired$x,paired$y),
             spearman=cor(paired$x,paired$y,method="spearman"))
}
relationships <- list()
ub <- unname(long_names["ub"])
for (k in unname(long_names)) {
  dates <- sort(unique(filtered[mark==k,date]))
  for (pair in combn(dates,2L,simplify=FALSE)) {
    relationships[[paste(k,pair[1],pair[2])]] <- correlations(
      filtered[mark==k & date==pair[1]],filtered[mark==k & date==pair[2]],
      "within_mark_between_dates",paste(k,pair[1]),paste(k,pair[2]))
  }
  if (k==ub) next
  relationships[[k]] <- correlations(by_mark[mark==ub],by_mark[mark==k],"date_mean_vs_ub",ub,k)
  for (dt in intersect(dates,unique(filtered[mark==ub,date]))) {
    relationships[[paste(k,dt)]] <- correlations(filtered[mark==ub & date==dt],filtered[mark==k & date==dt],
                                        "same_date_vs_ub",paste(ub,dt),paste(k,dt))
  }
}
results <- rbindlist(relationships)
print(results)
write_precise(results,file.path(out,"regional_maps_correlations.tsv"))

# 26c.3  Separate intergenic and genic quiet bins ----
# This source used arithmetic means of per-library shares, an offset of
# 1e-7 in share units, and centred on just the windows meeting the 200 kb
# requirement. Exclusions differ from the pooled comparison above.
partitions <- list()
for (rule in c("cre","bed")) {
  denom <- paste0(rule,"_readable")
  z[,denominator:=sum(get(denom)),by=srr]
  for (cls_name in c("inter","genic")) {
    field <- paste(rule,cls_name,sep="_")
    local <- z[mark!="k4",.(mu=mean(get(field)[genotype=="mut"]/denominator[genotype=="mut"]),
                              ct=mean(get(field)[genotype=="ctrl"]/denominator[genotype=="ctrl"])),
               by=.(mark,date,chrom,mb)]
    support <- areas[,.(chrom,mb,bp=get(field)*50)]
    local <- merge(local,support,by=c("chrom","mb"))[bp>=minimum_bp]
    local[,center:=log2(sum(mu)/sum(ct)),by=.(mark,date)]
    local[,lr:=log2((mu+1e-7)/(ct+1e-7))-center]
    partitions[[paste(rule,cls_name)]] <- cbind(exclusion=rule,cls=cls_name,local)
  }
}
comparison <- rbindlist(partitions)
write_precise(comparison,file.path(out,"class_maps.tsv.gz"))
regional <- comparison[exclusion=="cre",.(chrom,mb,lr,mark,date,cls)]
write_precise(regional,file.path(out,"map_intergenic_by_date.tsv.gz"))
across <- regional[,.(lr=mean(lr)),by=.(chrom,mb,mark,cls)]
write_precise(across,file.path(out,"map_by_class.tsv.gz"))
by_date <- regional[,{
  ids <- sort(unique(date))
  w <- dcast(.SD,chrom+mb~date,value.var="lr")
  r <- cor(as.matrix(w[,ids,with=FALSE]))
  list(n_mb=nrow(w),between_date_r_min=min(r[upper.tri(r)]),between_date_r_max=max(r[upper.tri(r)]))
},by=.(mark,cls)]
by_class <- across[,{
  w <- na.omit(dcast(.SD,chrom+mb~mark,value.var="lr"))
  list(n=nrow(w),ub_me1=cor(w$ub,w$me1),ub_ac=cor(w$ub,w$ac))
},by=cls]
between <- dcast(across[mark=="ub"],chrom+mb~cls,value.var="lr")
print(by_date)
print(by_class)
print(na.omit(between)[,.(n=.N,ub_genic_intergenic=cor(genic,inter))])
write_precise(by_date,file.path(out,"class_date_correlations.tsv"))
write_precise(by_class,file.path(out,"class_mark_correlations.tsv"))
cat("Saved retained windows and mark comparisons in",out,"\n")
