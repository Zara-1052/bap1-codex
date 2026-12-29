# 65_histones/01_runs/section_65c3_appended_summits.R
# Can summit locations appended to a full peak stand in for an independently fitted summit?
# Unit    A distinct appended interval and a separate 401 bp report.
# Inputs  65c run paths, 20 reports and two later P12 appended tables.
# Outputs 65_histones/01_runs/tables/{summit_identity.tsv,summit_matches.tsv.gz,
#         appended_rows.tsv.gz,appended.rds}.
# From research/R in mariner_env run   Rscript 65_histones/01_runs/section_65c3_appended_summits.R

source("shared/precision.R")
source("65_histones/01_runs/report_reader.R")
folder <- "65_histones/01_runs/tables"
reports <- readRDS(file.path(folder,"reports.rds"))
paths <- read.delim(file.path(folder,"run_paths.tsv"))
data.table::setDTthreads(1L)
comparisons <- list(
 adult_ub_fullpeak_ap=c("adult_ub_original_401","adult_ub_v2_401","adult_ub_v3_401","adult_ub_earlylate_401"),
 adult_ac_fullpeak_ap="adult_ac_401",
 adult_me3_fullpeak_ap="adult_me3_401",
 p12_ub_250823_ap=c("p12_ub_early_2025-05","p12_ub_08052025","p12_ub_261008_originaldb"),
 p12_ac_261031_fullpeak_ap=c("p12_ac_early_2025-05","p12_ac_08052025"),
 p12_me3_261031_fullpeak_ap=c("p12_me3_early_2025-05","p12_me3_08052025_CT"))

# 1. Some full peaks lack an appended summit. Others share a
# summit. Keep all rows for inspection but use the set of distinct
# nonmissing intervals as the denominator in the identity check.
for (label in c("p12_ac_261031_fullpeak","p12_me3_261031_fullpeak")) {
  path <- paths$path[match(label,paths$label)]
  appended <- read_report(sub("_results[.]txt$","_results_ap.txt",path))
  stopifnot(setequal(appended$data$coordinate,reports[[label]]$data$coordinate))
  reports[[paste0(label,"_ap")]] <- appended
}
full <- lapply(reports[names(comparisons)],"[[","data")
saveRDS(full,file.path(folder,"appended.rds"))
positions <- lapply(names(full),function(name) {
  d <- full[[name]]
  id <- interval_id(d$summit_chr,d$summit_start,d$summit_end)
  data.frame(run=name,peak=d$coordinate,chr=d$summit_chr,start=d$summit_start,end=d$summit_end,
             summit=id,missing=is.na(id),repeated=duplicated(id) & !is.na(id))
})
all <- do.call(rbind,positions)
print(with(all,table(run,missing)))
print(with(all,table(run,repeated)))
write_precise(all,file.path(folder,"appended_rows.tsv.gz"))

# 2. Exact equality requires both ends. For other appended
# positions find the closest start on the same chromosome and
# count starts that agree to within 25 bp. The sign is immaterial.
locations <- summaries <- list()
for (name in names(full)) {
  x <- all[all$run==name & !all$missing & !all$repeated,]
  for (label in comparisons[[name]]) {
    b <- reports[[label]]$data
    b <- b[!duplicated(b$coordinate),]
    exact <- x$summit %in% b$coordinate
    distance <- rep(Inf,nrow(x))
    for (chrom in unique(x$chr)) {
      rows <- which(x$chr==chrom)
      starts <- sort(b$start[b$chr==chrom])
      if (!length(starts)) next
      pos <- x$start[rows]
      j <- findInterval(pos,starts)
      lower <- starts[pmax(j,1L)]
      upper <- starts[pmin(j+1L,length(starts))]
      distance[rows] <- pmin(abs(pos-lower),abs(pos-upper))
    }
    near <- !exact & distance<=25L
    locations[[label]] <- data.frame(full_run=name,window_run=label,summit=x$summit,exact,distance,near)
    summaries[[label]] <- data.frame(full_run=name,window_run=label,full_distinct_summits=nrow(x),
      window_rows=nrow(b),exact_shared=sum(exact),frac_of_full=mean(exact),frac_of_window=sum(exact)/nrow(b),
      within_25bp_not_exact=sum(near))
  }
}
summary <- do.call(rbind,summaries)
print(summary[c("window_run","full_distinct_summits","exact_shared","frac_of_full")])
write_precise(summary,file.path(folder,"summit_identity.tsv"))
write_precise(do.call(rbind,locations),file.path(folder,"summit_matches.tsv.gz"))
cat("Saved all distinct and missing summit relationships in",folder,"\n")
