# 23_peak_coordinates/section_23co13_specificity_controls.R
# Does adding one base to a tested H2AK119ub peak alter the placement of its quiet control?
# Unit    one full-width peak and a control draw in each of six historical or corrected analyses
# Inputs  28b profiles, 28c placements and 28d peak measurements for both coordinate releases
# Outputs peak-level count changes and address and width changes among quiet controls
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co13_specificity_controls.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("23_peak_coordinates/paired_measurements.R")
study <- "28_specificity"
original <- file.path(study,"tables")
revised <- file.path(out,study)
releases <- c("float32","width_only","global","local","fixed","corrected")

# 23co13.1  Identify the changed bins and abundance screens ----
# Each full-width H2AK119ub interval enters with its own rounded bins.
# A bin shared with another called interval can contribute twice here.
# Keep the zero-based row index used by the random and simulated panels.
read_peaks <- function(folder,release) readRDS(file.path(folder,release,"null/ub_peaks.rds"))
a <- read_peaks(original,"corrected")
b <- read_peaks(revised,"corrected")
print(cbind(a[start%%50L==0L,.(chrom,start,end,b0,T)][1:5],
            b[which(a$start%%50L==0L)[1:5],.(converted_start=start,new_b0=b0,new_T=T)]))
peaks <- list()
for (release in releases) {
  a <- read_peaks(original,release)
  b <- read_peaks(revised,release)
  stopifnot(nrow(a)==nrow(b),all(a$chrom==b$chrom & a$set==b$set),
            all(a$start-1L==b$start & a$end==b$end),all(a$b1==b$b1))
  columns <- grep("^[cm]_[0-9]",names(a),value=TRUE)
  old_sum <- rowSums(as.matrix(a[,..columns]))
  new_sum <- rowSums(as.matrix(b[,..columns]))
  d <- a[,.(peak=.I-1L,chrom,set,workbook_start=start,bed_start=b$start,end,added_bins=b0-b$b0,
            added_readable_bp=b$readable_bp-readable_bp,added_counts=new_sum-old_sum,
            old_T=T,new_T=b$T,cre_changed=cre!=b$cre,active_changed=active_overlap!=b$active_overlap)]
  d[,changed_5:=(old_T>=5)!=(new_T>=5)]
  d[,changed_10:=(old_T>=10)!=(new_T>=10)]
  d[,changed_25:=(old_T>=25)!=(new_T>=25)]
  peaks[[release]] <- d
}
sites <- rbindlist(peaks,idcol="release")
print(sites[,.(n=.N,extra_bins=sum(added_bins),more_counts=sum(added_counts>0L),counts=sum(added_counts),
        changed_5=sum(changed_5),changed_10=sum(changed_10),changed_25=sum(changed_25)),by=release])
write_precise(sites,file.path(summary_dir,"specificity_peak_counts.tsv.gz"))

# 23co13.2  Trace draw IDs before comparing random locations ----
# The primary target width depends on the entire panel's density ratio.
# Even a single changed width can alter the sequence of rejected starts.
# Match by source peak and draw, then compare the genomic coordinates.
# 'fixed' repeats the local placement under a corrected blacklist.
locations <- status <- list()
for (release in setdiff(releases,"fixed")) {
  for (formula in c("q01","q0")) for (family in c("ub","me3")) {
    file <- file.path(release,"placement",paste0(family,"_",formula,".rds"))
    place <- paired_rows(readRDS(file.path(original,file)),readRDS(file.path(revised,file)),
              c("universe","space","kind","draw","seed","peak"))
    old <- place$as_read
    new <- place$workbook
    d <- old[,.(universe,space,kind,draw,seed,peak,chrom,start,end,quiet_bins,attempts,placed)]
    d[,new_chrom:=new$chrom]
    d[,new_start:=new$start]
    d[,new_end:=new$end]
    d[,new_bins:=new$quiet_bins]
    d[,new_attempts:=new$attempts]
    d[,new_placed:=new$placed]
    d[,both:=placed & new_placed]
    d[,moved:=both & (chrom!=new_chrom | start!=new_start | end!=new_end)]
    id <- paste(release,formula,family)
    status[[id]] <- d[,.(release,draws=.N,placed=sum(placed),newly_placed=sum(!placed & new_placed),
      newly_missing=sum(placed & !new_placed),width_changed=sum(quiet_bins!=new_bins,na.rm=TRUE),
      attempts_changed=sum(attempts!=new_attempts),moved=sum(moved)),by=.(universe,space,kind,draw,seed)]
    if (release=="corrected" & family=="ub" & formula=="q01") locations[[id]] <- d
  }
}
draws <- rbindlist(status)
print(draws[release=="corrected",.(draws=sum(draws),changed_width=sum(width_changed),
           moved=sum(moved)),by=.(universe,space,kind)])
write_precise(draws,file.path(summary_dir,"specificity_draws.tsv"))
write_precise(rbindlist(locations),file.path(summary_dir,"specificity_ub_draws.tsv.gz"))
cat("Saved screen and draw differences in",summary_dir,"\n")
