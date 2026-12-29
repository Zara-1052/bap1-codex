# 22_ubiquitin/section_22e_shares.R
# Is the drop in H2AK119ub library share specific to H3K27me3 domains?
# Unit: composition within an adult library, then mutant minus control
# mean log2 share within a collection date. Give each paired date one vote.
# Inputs: 22a territory and the complete 22d library counts.
# Outputs: tables/{class_counts.tsv,library_shares.tsv,date_effects.tsv},
# crosstabs, the historical numerator convention and change tables.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22e_shares.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
out <- overlay_root
history <- file.path(out,"historical")
dir.create(history,showWarnings=FALSE)
libraries <- fread("22_ubiquitin/tables/library_key.tsv")
territory <- fread(file.path(out,"territory.tsv"))
readable <- class_names[1:7]
assay_names <- c(ub="H2AK119ubLate",ac="H3K27acLate",k4="H3K4me3",me1="H3K27me1Late")
measures <- c(readable,"quiet","outside_peaks","ov_up","ov_down","ov_invariant")

# 22e.1  Verify that the eight classes exhaust each individual library ----
# The overlay can overlap any control class. Count it on that same grid
# without including its fragments twice in the library denominator.
load_class_cells <- function(sample,path) {
  value <- readRDS(file.path(path,paste0(sample,".rds")))
  stopifnot(sum(value$cells)==value$counts$n_unique,
            sum(value$cells[1:28])==value$counts$readable_total)
  list(totals=cbind(library=sample,value$counts),
       cells=data.table(library=sample, cls=rep(class_names,each=4),ovl=rep(overlay_names,8),n=value$cells))
}
results <- lapply(libraries$library,load_class_cells,path=file.path(out,"counts"))
totals <- rbindlist(lapply(results,"[[","totals"))
cells <- rbindlist(lapply(results,"[[","cells"))
# In the workbook-origin comparison 92o3d remeasures the even-span
# diagnostic separately from the joint class and overlay counts.
if (workbook_start) {
  ties <- fread(file.path(out,"midpoint_ties.tsv"))
  totals <- merge(totals,ties[,.(library,midpoint_bin_changes,midpoint_cell_changes)],
                  by="library",all=TRUE)
  stopifnot(!anyNA(totals$midpoint_cell_changes))
}
counts <- merge(libraries,totals,by="library")
stopifnot(nrow(counts)==nrow(libraries), !anyDuplicated(counts$library))
fwrite(counts,file.path(out,"class_counts.tsv"),sep="\t",na="NA")
fwrite(cells,file.path(out,"class_overlay_counts.tsv.gz"),sep="\t")
print(counts[, .(n=.N, count=sum(as.numeric(n_unique)), readable=sum(as.numeric(readable_total)),
                 midpoint_cells_moved=sum(midpoint_cell_changes)),by=.(stage,assay)])

# 22e.2  Compare all measured domains to all unmarked chromatin ----
# Each numerator and the total exclude inaccessible bins. A decrease in
# every quiet class can occur when another class acquires more fragments
# even if the absolute abundance in the quiet territory is unchanged.
adult <- counts[stage=="adult" & mark %in% names(assay_names)]
adult[, study:=unname(assay_names[mark])]
example <- adult[library=="H2AK119ubLateCtrl1"]
cat(example$library,"H3K27me3-only share",example$n_me3_only / example$readable_total,
    "quiet share",(example$n_quiet_inter+example$n_quiet_genic)/example$readable_total,"\n")
example_cells <- cells[library==example$library]
print(dcast(example_cells,cls~ovl,value.var="n"))

# Earlier reports counted even unreadable overlay fragments but used only
# readable fragments in the denominator. Save that definition unchanged
# and separately restrict each overlay to labels 0–6.
adult_cells <- merge(adult[, .(library,genotype,date,study,readable_total)],cells,by="library")
overlay_exclusions <- adult_cells[cls=="unreadable" & ovl!="none",
                                   .(library,study,date,genotype,ovl,excluded=n)]
fwrite(overlay_exclusions,file.path(out,"overlay_exclusions.tsv"),sep="\t")
share_table <- function(data,consistent) {
  selected <- c("n_all","n_q30","n_unique",paste0("n_",class_names),"n_ov_up","n_ov_down","n_ov_invariant")
  quantity <- data[, ..selected]
  s <- cbind(data[,.(mark=study,srr)],quantity,
             data[,.(public_name=library,date,age,sex,genotype,readable_total)])
  for (k in readable) s[, (paste0("s_",k)) := get(paste0("n_",k))/readable_total]
  s[, s_quiet:=s_quiet_inter+s_quiet_genic]
  s[, s_outside_peaks:=s_quiet+s_flank]
  for (k in overlay_names[-1]) {
    label <- paste0("n_ov_",k)
    if (consistent) {
      excluded <- overlay_exclusions[ovl==k]
      count <- excluded$excluded[match(s$public_name,excluded$library)]
      set(s,j=label,value=s[[label]]-count)
    }
    s[, (paste0("s_ov_",k)):=get(label)/readable_total]
  }
  stopifnot(all(abs(rowSums(s[,paste0("s_",readable),with=FALSE])-1)<1e-12))
  s
}
date_contrasts <- function(shares) {
  pairs <- shares[, .(n_ctrl=sum(genotype=="ctrl"),n_mut=sum(genotype=="mut")), by=.(mark,date)]
  valid <- pairs[n_ctrl>0 & n_mut>0]
  paired <- shares[valid,on=c("mark","date"),nomatch=0L]
  differences <- paired[, lapply(.SD,function(x)mean(log2(x[genotype=="mut"])) -
                                           mean(log2(x[genotype=="ctrl"]))),
                        by=.(mark,date,n_ctrl,n_mut),.SDcols=paste0("s_",measures)]
  setnames(differences,paste0("s_",measures),measures)
  differences
}
historical <- share_table(adult,FALSE)
revised <- share_table(adult,TRUE)
old <- date_contrasts(historical)
current <- date_contrasts(revised)
write_precise(historical,file.path(history,"library_shares.tsv"))
write_precise(old,file.path(history,"date_effects.tsv"))
write_precise(revised,file.path(out,"library_shares.tsv"))
write_precise(current,file.path(out,"date_effects.tsv"))
paired_dates <- unique(current[, .(mark,date)])
unpaired <- historical[!paired_dates,on=.(mark,date)]
print(unpaired[, .(mark,date,genotype,public_name)])
fwrite(unpaired,file.path(out,"unpaired_libraries.tsv"),sep="\t")
adjustment <- merge(old,current,by=c("mark","date"),suffixes=c("_historical","_readable"))
for (metric in measures) {
  original <- adjustment[[paste0(metric,"_historical")]]
  updated <- adjustment[[paste0(metric,"_readable")]]
  adjustment[, (paste0("change_",metric)) := updated - original]
}
write_precise(adjustment,file.path(out,"overlay_changes.tsv"))
print(adjustment[, .(mark,date,change_ov_up,change_ov_down,change_ov_invariant)])
current[, me3_minus_quiet := me3_only-quiet]
print(current[mark=="H2AK119ubLate",.(date,n_ctrl,n_mut,me3_only,quiet,active,me3_minus_quiet)])
date_means <- current[,lapply(.SD,mean),by=mark,.SDcols=c(measures,"me3_minus_quiet")]
print(date_means[, .(mark,me3_only,quiet,active,me3_minus_quiet)])
write_precise(date_means,file.path(out,"mean_date_effects.tsv"))

# 22e.3  Where do DiffBind gain and loss fragments fall? ----
# Pooling counts answers a location question. The genotype effects below
# first return to the individual samples and their original date blocks.
ub <- adult_cells[study=="H2AK119ubLate"]
fwrite(ub[,.(public_name=library,date,genotype,cls,ovl,n)],file.path(out,"crosstab_counts.tsv"),sep="\t")
usable <- ub[cls!="unreadable"]
pooled <- usable[,.(n=sum(n)),by=.(genotype,cls,ovl)]
pooled[, pct_readable:=100*n/sum(n),by=genotype]
pooled[, pct_overlay:=100*n/sum(n),by=.(genotype,ovl)]
write_precise(pooled,file.path(out,"pooled_locations.tsv"))
usable[, share:=n/readable_total]
class_changes <- function(x, label) {
  one <- x[,.(portion=sum(share)),by=.(library,date,genotype,cls)]
  one[, .(set=label,log2_mut_ctrl=mean(log2(portion[genotype=="mut"]))-
                            mean(log2(portion[genotype=="ctrl"]))),by=.(date,cls)]
}
paired_class <- rbind(class_changes(usable,"class_all"),
                      class_changes(usable[ovl %in% c("none","invariant")],"class_excl_updown"))
write_precise(paired_class,file.path(out,"crosstab_date_effects.tsv"))

# 22e.4  Repeat the recorded sensitivity excluding the Cre-positive control ----
# The original check also displays the archived overlay definition. Use
# it here so omitting the library is the only change in this comparison.
drop_one <- function(x) {
  z <- date_contrasts(x)
  z[, me3_minus_quiet:=me3_only-quiet]
  columns <- c(readable,"ov_up","ov_down","quiet","me3_minus_quiet")
  colMeans(z[,..columns])
}
all_controls <- drop_one(historical[mark=="H2AK119ubLate"])
without_three <- drop_one(historical[mark=="H2AK119ubLate" & public_name!="H2AK119ubLateCtrl3"])
omitted <- data.table(class=names(all_controls),all_libraries=all_controls,
                      without_Ctrl3=without_three,difference=without_three-all_controls)
print(omitted)
write_precise(omitted,file.path(out,"leave_ctrl3_out.tsv"))
cat("Saved adult library shares, date comparisons and sensitivity tables in",out,"\n")
