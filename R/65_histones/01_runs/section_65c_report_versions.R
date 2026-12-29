# 65_histones/01_runs/section_65c_report_versions.R
# Which measurements underlie the adult and P12 differential histone claims?
# Unit    One tested position in one laboratory export, before assigning a biological direction.
# Inputs  Full peaks, summit windows, previous groupings and Cre-filtered releases below.
# Outputs 65_histones/01_runs/tables/{reports.rds,run_inventory.tsv,text_numbers.tsv,
#         v_counts.tsv,crefiltered.tsv,short_peaks.tsv.gz}.
# From research/R in mariner_env run   Rscript 65_histones/01_runs/section_65c_report_versions.R

source("shared/precision.R")
source("65_histones/01_runs/report_reader.R")
folder <- "65_histones/01_runs/tables"
lab <- Sys.getenv("LAB_2","/data2/rs_256")
dpa <- file.path(lab,"workdir/DPA")
local <- file.path(lab,"hic/cool/mariner_hi-c/peaks/diffbind")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)

# 1. Keep the two lab names for the same report together. A dash
# means the independent 17-report review did not use that version.
# The developmental contrast belongs to a separate question.
runs <- read.table(text="
label review mark age folder name
adult_ub_original_401 adult_ub_401_original H2AK119ub adult original H2AK119ub_adult_BAP1
adult_ub_v2_401 adult_ub_401_v2 H2AK119ub adult fin_forfigures H2AK119ub_adult_BAP1_v2
adult_ub_v3_401 adult_ub_401_v3 H2AK119ub adult fin_forfigures H2AK119ub_adult_BAP1_v3
adult_ub_fullpeak_ap adult_ub_full H2AK119ub adult local K119ub
adult_ub_earlylate_401 - H2AK119ub dev development earlylate_v2
p12_ub_early_2025-05 p12_ub_401_may25 H2AK119ub P12 early H2AK119ub_early_BAP1
p12_ub_08052025 p12_ub_401_aug25 H2AK119ub P12 early K119ub_P12_08052025
p12_ub_250823 p12_ub_full_250823 H2AK119ub P12 early 250823_Bap1_early_K119ub
p12_ub_250823_ap - H2AK119ub P12 early 250823_Bap1_early_K119ub
p12_ub_261008_originaldb - H2AK119ub P12 early 261008_P12K119ub_originaldb
adult_ac_401 adult_ac_401 H3K27ac adult fin_forfigures H3K27ac_adult_BAP1
adult_ac_fullpeak_ap adult_ac_full H3K27ac adult local K27ac
p12_ac_early_2025-05 p12_ac_401_may25 H3K27ac P12 early H3K27ac_early_BAP1
p12_ac_08052025 p12_ac_401_aug25 H3K27ac P12 early K27ac_P12_08052025
p12_ac_261031_fullpeak p12_ac_full_261031 H3K27ac P12 early 261031_P12_K27ac_fullpeak
adult_me3_401 adult_me3_401 H3K27me3 adult fin_forfigures H3K27me3_adult_BAP1
adult_me3_fullpeak_ap adult_me3_full H3K27me3 adult local K27me3
p12_me3_early_2025-05 p12_me3_401_may25 H3K27me3 P12 early H3K27me3_early_BAP1
p12_me3_08052025_CT p12_me3_401_aug25CT H3K27me3 P12 early K27me3_P12_08052025_CT
p12_me3_261031_fullpeak p12_me3_full_261031 H3K27me3 P12 early 261031_P12_K27me3_fullpeak
",header=TRUE,stringsAsFactors=FALSE)
suffix <- ifelse(runs$label=="p12_ub_250823_ap","_diffbind_results_ap.txt","_diffbind_results.txt")
runs$path <- with(runs,file.path(dpa,folder,name,paste0(name,suffix)))
adult <- runs$folder=="local"
runs$path[adult] <- file.path(local,paste0(runs$name[adult],"_diffbind_results_summit_appended_ap.txt"))
dev <- runs$folder=="development"
runs$path[dev] <- file.path(dpa,runs$name[dev],paste0(runs$name[dev],suffix[dev]))
if (!all(file.exists(runs$path))) stop("Missing source ",runs$path[!file.exists(runs$path)][1])
write_precise(runs,file.path(folder,"run_paths.tsv"))

# 2. Compare the headed full-peak table with a headerless candidate.
# Preserve A and B as read until overlapping comparisons and label
# partitions establish their directions. Never use a reported call
# count to choose how an earlier table is parsed.
reports <- setNames(lapply(runs$path,read_report),runs$label)
full <- reports$adult_ub_fullpeak_ap$data
window <- reports$adult_ub_v2_401$data
print(head(full,3))
print(head(window,3))
print(table(full$up,full$down))
saveRDS(reports,file.path(folder,"reports.rds"))

# 3. Measure calls and denominators separately. A significant call
# can be a gain or loss. A loss as a fraction of *all* regions has a
# different denominator from its fraction of significant regions.
describe <- function(i) {
  r <- runs[i,]
  info <- reports[[r$label]]
  d <- info$data
  n <- nrow(d)
  high <- sum(d$up)
  low <- sum(d$down)
  total <- sum(d$significant)
  chromosomes <- sort(unique(d$chr),method="radix")
  explicit <- chromosomes[chromosomes %in% c("chrM","chrX","chrY")]
  inclusive <- d$end-d$start+1L
  stopifnot(all(d$width==inclusive))
  data.frame(label=r$label,mark=r$mark,age=r$age,path=r$path,exists=file.exists(r$path),
    mtime_utc=format(file.mtime(r$path),tz="UTC",format="%Y-%m-%d %H:%M"),
    sha16=substr(digest::digest(r$path,file=TRUE,algo="sha256"),1L,16L),
    headed=info$headed,geometry=if (info$appended) "full_peak(Peak_*)" else "seqnames/start/end",
    conc_columns=paste(info$concentration,collapse=";"),rows=n,
    width_min=min(inclusive),width_median=median(inclusive),width_max=max(inclusive),
    n_width_401=sum(inclusive==401L),sig=total,up=high,down=low,
    down_over_sig=low/max(total,1L),down_over_rows=low/n,up_over_rows=high/n,n_chrom=length(chromosomes),
    nonautosomal=paste(explicit,collapse=";"),summit_na=if (info$appended) sum(is.na(d$summit_start)) else -1L,
    fold_sign_vs_conc=sum((d$A-d$B)*d$Fold<0),sig_le=sum(d$FDR<=.05),
    median_abs_fold_sig=median(abs(d$Fold[d$significant])),mean_abs_fold_all=mean(abs(d$Fold)),
    max_neglog10_fdr=-log10(min(d$FDR)),n_width_lt150=sum(inclusive<150L),
    min_BED=min(inclusive-1L),n_BED_lt150=sum(inclusive-1L<150L),
    duplicates=sum(duplicated(d$coordinate)),unreported_contigs=length(setdiff(chromosomes,paste0("chr",c(1:19,"X","Y","M")))))
}
summary <- do.call(rbind,lapply(seq_len(nrow(runs)),describe))
print(summary[c("label","rows","sig","up","down","width_median","n_width_lt150")])
write_precise(summary,file.path(folder,"run_inventory.tsv"))
text <- with(summary,data.frame(label,mark,age,rows,sig,up,down,
  pct_up_of_rows=100*up_over_rows,pct_down_of_rows=100*down_over_rows,
  pct_down_of_sig=100*down_over_sig,down_over_up=down/pmax(1,up),
  median_abs_fold_sig,max_neglog10_fdr))
write_precise(text,file.path(folder,"text_numbers.tsv"))
review <- with(summary,data.frame(table=runs$review,header=headed,n=rows,up,down,calls=up+down,
   down_pct_regions=100*down_over_rows,down_over_up=ifelse(up==0,NA_real_,down/up),
   sig_le,min_width=width_min,n_width_lt150,median_abs_fold_sig,mean_abs_fold_all))
write_precise(subset(review,table!="-"),file.path(folder,"v_counts.tsv"))

# 4. Keep the filtered adult releases and inspect every short peak.
# Compute the observed coordinate lengths as well as DiffBind width.
filtered <- short <- list()
for (i in which(adult)) {
  id <- runs$label[i]
  d <- reports[[id]]$data
  f <- sub("[.]txt$","_crefiltered.txt",runs$path[i])
  if (file.exists(f)) {
    y <- read_report(f)$data
    k <- match(y$coordinate,d$coordinate)
    stopifnot(!anyNA(k),!anyDuplicated(k),all(y$up==d$up[k]),all(y$down==d$down[k]))
    filtered[[id]] <- data.frame(label=id,file=f,rows=nrow(y),up=sum(y$up),down=sum(y$down),
       down_pct=100*mean(y$down),down_over_up=sum(y$down)/sum(y$up))
    write_precise(data.frame(row=d$row,coordinate=d$coordinate,retained=d$coordinate %in% y$coordinate),
                  file.path(folder,paste0(id,"_cre.tsv.gz")))
  }
  narrow <- d$end-d$start<150L
  short[[id]] <- data.frame(label=id,d[narrow,c("row","chr","start","end","width","Fold","FDR")],
                             bed_width=d$end[narrow]-d$start[narrow])
}
print(do.call(rbind,filtered))
write_precise(do.call(rbind,filtered),file.path(folder,"crefiltered.tsv"))
write_precise(do.call(rbind,short),file.path(folder,"short_peaks.tsv.gz"))
cat("Saved 20 full, summit and historical releases in",folder,"\n")
