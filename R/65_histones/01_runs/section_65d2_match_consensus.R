# 65_histones/01_runs/section_65d2_match_consensus.R
# Which consensus construction agrees with the full peak and summit reports?
# Unit    A tested interval and its proposed parent region set.
# Inputs  65c and 65c3 reports, 65d shared regions, Epi lists and three mm10 blacklists.
# Outputs 65_histones/01_runs/consensus/{consensus_identity,window_sheet_identity,
#         strict_identity,strict_windows,me3_extras}.tsv and complete match records.
# From research/R in mariner_env run   Rscript 65_histones/01_runs/section_65d2_match_consensus.R

suppressPackageStartupMessages(library(GenomicRanges))
source("shared/precision.R")
source("64_atac/peak_intervals.R")
folder <- "65_histones/01_runs/tables"
out <- "65_histones/01_runs/consensus"
epi <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi")
repo <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
runs <- read.delim(file.path(folder,"run_paths.tsv"))
reports <- readRDS(file.path(folder,"reports.rds"))
peaks <- readRDS(file.path(folder,"appended.rds"))
sets <- readRDS(file.path(out,"by_sheet.rds"))
data.table::setDTthreads(1L)

# 1. Full peaks permit an exact two-end comparison. Test both the
# numerical starts and the coordinate conversion. The older coverage
# used book-ended merging. Separate the strict package reconstruction.
labels <- c(ub="adult_ub_fullpeak_ap",ac="adult_ac_fullpeak_ap",me3="adult_me3_fullpeak_ap",
            p12ac="p12_ac_261031_fullpeak_ap",p12me3="p12_me3_261031_fullpeak_ap",
            p12ub="p12_ub_250823_ap")
candidates <- list(ub=c("ub","ub4"),ac="ac",me3="me3",p12ac=c("p12ac","p12ac3"),
                   p12me3="p12me3",p12ub=c("p12ub","p12ub_old"))
earlier <- list(ub=c("K119ub_consensus.bed","K119ub_consensus_v3.bed"),
                ac="K27ac_consensus.bed",me3="K27me3_consensus.bed")
find_keys <- function(d,file,candidate,label) {
  raw <- bed_key(d)
  shifted <- bed_key(transform(d,start=start-1L))
  bed <- bed_key(candidate)
  keys <- data.frame(row=d$row,as_written=match(raw,bed),minus_one=match(shifted,bed))
  n <- length(unique(raw))
  same <- length(intersect(bed,raw))
  lower <- length(intersect(bed,shifted))
  summary <- data.frame(table=file,consensus=label,table_rows=nrow(d),table_distinct=n,
             consensus_rows=length(unique(bed)),exact_start_minus1=lower,exact_start_asis=same,
             frac_table_matched=max(lower,same)/n)
  list(summary=summary,keys=keys,unmatched=candidate[!bed %in% raw,])
}
identities <- records <- strict <- list()
for (key in names(labels)) {
  name <- labels[[key]]
  d <- peaks[[name]]
  path <- runs$path[match(name,runs$label)]
  if (is.na(path)) {
    base <- runs$path[match(sub("_ap$","",name),runs$label)]
    path <- sub("_results[.]txt$","_results_ap.txt",base)
  }
  for (file in earlier[[key]]) {
    label <- paste0("lab_file:",file)
    comparison <- find_keys(d,basename(path),read_bed(file.path(epi,file)),label)
    records[[paste(key,label)]] <- comparison
    identities[[paste(key,label)]] <- comparison$summary
  }
  for (candidate in candidates[[key]]) {
    source <- sets[[candidate]]
    if (is.null(source)) next
    sheet <- unique(source$files$name)
    options <- c("methods_rule(min0)"="shared","methods_rule(min150)"="filtered",
                 "diffbind_minOverlap2"="extent","strict_overlap"="native")
    for (method in names(options)) {
      label <- paste(method,sheet,sep=":")
      id <- paste(key,label)
      matched <- find_keys(d,basename(path),source[[options[[method]]]],label)
      records[[id]] <- matched
      if (method=="strict_overlap" || !all(source$files$present)) strict[[id]] <- matched$summary
      else identities[[id]] <- matched$summary
    }
  }
}
identity <- do.call(rbind,identities)
print(subset(identity,frac_table_matched>.95)[c("consensus","table_rows","exact_start_asis")])
write_precise(identity,file.path(out,"consensus_identity.tsv"))
write_precise(do.call(rbind,strict),file.path(out,"strict_identity.tsv"))
saveRDS(records,file.path(out,"consensus_records.rds"))

# 2. A summit window can extend beyond a narrow peak. Compare
# full containment and any overlap independently. Count how many
# windows touch each proposed parent, including unused parents.
panels <- list(adult_ub_original_401=c("ub_first8","ub","ub4"),
  adult_ub_v2_401=c("ub_first8","ub","ub4"),adult_ub_v3_401=c("ub_first8","ub","ub4"),
  adult_ac_401="ac",adult_me3_401="me3",p12_ub_08052025="p12ub",
  "p12_ac_early_2025-05"=c("p12ac3","p12ac"),p12_ac_08052025=c("p12ac3","p12ac"),
  p12_me3_08052025_CT="p12me3")
names_used <- c(ub_first8="first8_P56_P68_P51",ub="6v6_instance",ub4="4v4_v3_P51_P60",
  ac="5v5_instance",me3="4v4_instance",p12ub="4v4_P12",p12ac3="3v3_P12_instance",
  p12ac="4v4_08052025",p12me3="4v4_P12_instance")
windows <- evidence <- list()
for (kind in c("extent","native")) {
  checks <- list()
  for (run in names(panels)) for (label in panels[[run]]) {
    d <- reports[[run]]$data
    a <- with(d,GRanges(chr,IRanges(start,end)))
    b <- bed_ranges(sets[[label]][[kind]])
    common <- union(seqlevels(a),seqlevels(b))
    seqlevels(a) <- common
    seqlevels(b) <- common
    contained <- countOverlaps(a,b,type="within",ignore.strand=TRUE)>0L
    h <- findOverlaps(a,b,ignore.strand=TRUE)
    per <- subjectHits(h)
    n <- tabulate(per,nbins=length(b))
    evidence[[paste(run,label,kind)]] <- list(window_row=d$row[queryHits(h)],parent=per,
        contained=contained,multiplicity=n)
    checks[[paste(run,label)]] <- data.frame(run,candidate=names_used[[label]],
      n_peak_files=nrow(sets[[label]]$files),consensus_regions=length(n),run_rows=nrow(d),
      windows_fully_inside=sum(contained),frac_windows_inside=mean(contained),
      regions_with_0_windows=sum(n==0L),regions_with_1=sum(n==1L),regions_with_2plus=sum(n>=2L))
  }
  windows[[kind]] <- do.call(rbind,checks)
}
print(windows$extent[c("run","candidate","windows_fully_inside","regions_with_2plus")])
write_precise(windows$extent,file.path(out,"window_sheet_identity.tsv"))
write_precise(windows$native,file.path(out,"strict_windows.tsv"))
saveRDS(evidence,file.path(out,"window_records.rds"))

# 3. The adult H3K27me3 unfiltered union recovers all tested
# regions but has extra rows. How many overlap the candidate
# blacklist versions? Use the actual input BED coordinates.
z <- records[["me3 methods_rule(min0):K27me3samples_instance.csv"]]$unmatched
masks <- c(merged="abc/reference/mm10_merged_blacklist.bed",
           lab="lab/pipeline-scripts/cutruntools/mm10.blacklist.bed",
           encode="tads/mm10-blacklist.v2.bed")
for (name in names(masks)) {
  reference <- read_bed(file.path(repo,masks[[name]]))
  q <- bed_ranges(z)
  b <- bed_ranges(reference)
  common <- union(seqlevels(q),seqlevels(b))
  seqlevels(q) <- common
  seqlevels(b) <- common
  z[[name]] <- countOverlaps(q,b)>0L
}
print(colSums(z[names(masks)]))
write_precise(z,file.path(out,"me3_extras.tsv"))
cat("Saved peak identities and window overlap multiplicities in",out,"\n")
