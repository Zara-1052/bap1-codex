# 64_atac/section_64r_cre_regions.R
# How many changed regions are flagged by the laboratory Cre list or large background shifts?
# Unit    One laboratory full peak or summit window with its run-specific call.
# Inputs  64b reported intervals, 64b2 figure files, 64q background estimates and lab Cre BED.
# Outputs 64_atac/regional/{cre_windows,cre_comparison,artifact_difference,flagged_totals}.tsv,
#         all flagged rows, extra figure rows and laboratory removal identities.
# From research/R run   Rscript 64_atac/section_64r_cre_regions.R

source("shared/precision.R")
source("64_atac/peak_intervals.R")
out <- "64_atac/regional"
folder <- "64_atac/tables"
lab <- Sys.getenv("LAB_2","/data2/rs_256")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
cre <- read.delim(file.path(repos,"mariner_hi-c/tads/cre_artifact_blacklist.bed"),header=FALSE,
                  col.names=c("chr","start","end","window"))
files <- read.delim(file.path(folder,"artifact_membership.tsv.gz"))
reports <- readRDS(file.path(folder,"reports.rds"))
background <- read.delim(file.path(out,"background_by_date.tsv"))
data.table::setDTthreads(1L)

# 1. Keep the original BED boundaries and report which same-run
# calls overlap a Cre region. Summit workbook positions are
# one-based closed. The older audit copied the start unchanged,
# so keep a historical and an intended-coordinate result.
full <- with(reports$full,data.frame(rid,chr=Peak_Chr,start=Peak_Start,end=Peak_End,Fold,FDR))
summit <- with(reports$summit,data.frame(rid,chr=seqnames,start,end,Fold,FDR))
tables <- list(full=full,summit=summit,summit_bed=transform(summit,start=start-1L))
hit_window <- function(d,window) {
  d$chr==window$chr & d$end>window$start & d$start<window$end
}
hit_any <- function(d,windows) {
  use <- rep(FALSE,nrow(d))
  for (i in seq_len(nrow(windows))) use <- use | hit_window(d,windows[i,])
  use
}
screen <- function(d,windows) {
  do.call(rbind,lapply(seq_len(nrow(windows)),function(i) {
    window <- windows[i,]
    x <- d[hit_window(d,window),]
    data.frame(window[c("window","chr","start","end")],peaks=nrow(x),
       up=sum(x$FDR<.05 & x$Fold>0),down=sum(x$FDR<.05 & x$Fold<0),median_fold=median(x$Fold))
  }))
}
write_precise(screen(full,cre),file.path(out,"cre_windows.tsv"))
outliers <- subset(background,rule=="reported" & eligible & abs(bg_z)>4)
shift <- with(outliers,data.frame(window=paste(chr,mb2,"outlier",sep="_"),chr,
                                  start=mb2*2e6,end=(mb2+1L)*2e6))
wider <- data.frame(window="chr14_2_8Mb",chr="chr14",start=2e6,end=8e6)
windows <- rbind(cre,shift,wider)
checks <- identities <- total <- list()
for (name in names(tables)) {
  d <- tables[[name]]
  checks[[name]] <- data.frame(run=name,screen(d,windows))
  d$cre <- hit_any(d,cre)
  d$background <- hit_any(d,shift)
  flagged <- d$cre | d$background
  calls <- d$FDR<.05
  total[[name]] <- data.frame(run=name,regions=nrow(d),called=sum(calls),cre=sum(calls & d$cre),
    background=sum(calls & d$background),both=sum(calls & d$cre & d$background),
    any=sum(calls & flagged),pct=100*sum(calls & flagged)/sum(calls))
  identities[[name]] <- data.frame(run=name,d[flagged,])
}
print(checks$full)
print(do.call(rbind,total))
write_precise(do.call(rbind,checks),file.path(out,"cre_comparison.tsv"))
write_precise(do.call(rbind,total),file.path(out,"flagged_totals.tsv"))
write_precise(do.call(rbind,identities),file.path(out,"flagged_rows.tsv.gz"))

# 2. The .bed export and the alternative default summits differ
# at a small number of windows. Retain both directions of the
# difference and inspect all rows outside the three Cre intervals.
extras <- summary <- list()
for (direction in c("up","down")) {
  f <- paste0("ATAC_",direction,".bed")
  a <- files[endsWith(files$artifact,paste0("genomewide_plots/",f)),bed_fields]
  b <- files[endsWith(files$artifact,paste0("default_summits/",f)),bed_fields]
  stopifnot(nrow(a)>0,nrow(b)>0,!anyDuplicated(bed_key(a)),!anyDuplicated(bed_key(b)))
  plotted <- a[!bed_key(a) %in% bed_key(b),]
  other <- b[!bed_key(b) %in% bed_key(a),]
  listed <- rbind(plotted,other)
  origin <- rep(c("plot","default"),c(nrow(plotted),nrow(other)))
  extras[[direction]] <- data.frame(direction,origin,listed,cre=hit_any(listed,cre))
  summary[[direction]] <- data.frame(direction,plot=nrow(a),default=nrow(b),
      only_plot=nrow(plotted),in_cre=sum(hit_any(plotted,cre)),only_default=nrow(other))
}
different <- do.call(rbind,extras)
print(subset(different,!cre))
write_precise(different,file.path(out,"extra_plot_rows.tsv"))
write_precise(do.call(rbind,summary),file.path(out,"artifact_difference.tsv"))

# 3. Two laboratory copies preserve the excluded rows and the
# remainder. Track each full peak by both ends before comparing
# the membership to the interval calculation.
prefix <- file.path(lab,"hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap")
membership <- function(suffix) {
  d <- read.delim(paste0(prefix,suffix,".txt"))
  k <- with(d,paste(Peak_Chr,Peak_Start,Peak_End))
  j <- match(k,with(full,paste(chr,start,end)))
  stopifnot(!anyNA(j),!anyDuplicated(j),all(sign(d$Fold)==sign(full$Fold[j])),
            all((d$FDR<.05)==(full$FDR[j]<.05)))
  seq_len(nrow(full)) %in% j
}
evidence <- data.frame(full,cre=hit_any(full,cre),
   removed=membership("_cre_removed"),retained=membership("_crefiltered"))
print(with(evidence,table(cre,removed,retained)))
write_precise(evidence,file.path(out,"cre_membership.tsv.gz"))
cat("Saved complete, figure-only and excluded rows in",out,"\n")
