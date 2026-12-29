# 65_histones/04_overlap/section_65s2_earlier_panels.R
# Which definitions support the older overlap plots?
# Unit    One directed pair of interval sets in a dated laboratory run.
# Inputs  65s stored cells and recovered interval lists, 65t DiffBind rows,
#         older summit BEDs, 65t genomic mask and the stored native P values.
# Outputs 65_histones/04_overlap/tables/{earlier_stats,earlier_recount,
#         genome_counts,earlier_beds}.tsv and march_sets.rds.
# From research/R in mariner_env run
# Rscript 65_histones/04_overlap/section_65s2_earlier_panels.R

source("31_panels/panel_intervals.R")
source("shared/precision.R")
out <- "65_histones/04_overlap/tables"
root <- "/data2/rs_256/workdir/overlap"
reports <- readRDS(file.path(out,"reports.rds"))
sets <- readRDS(file.path(out,"archived_intervals.rds"))
mask <- readRDS(file.path(out,"control_marks.rds"))$mask
cells <- read.delim(file.path(out,"archive_cells.tsv"))
genome_files <- file.path(root,"diffpeaks/regions/analyze")
age_files <- file.path(root,"ub_histone_peaks")

# 1. Native objects retain moments and nominal P values, without
# per-trial positions. The normalization uses the size of the
# randomized query. The reverse orientation can differ substantially.
stats <- cells
stats$standardized <- round((cells$overlaps-cells$mean)/cells$sd,4)
stats$normalized <- stats$standardized/sqrt(stats$n_query)
stats$padj <- ave(cells$p,cells$archive,cells$source,
                  FUN=function(p) round(p.adjust(p,"BH"),4))
stats$log2_oe <- ifelse(stats$overlaps==0,-10,
                   ifelse(stats$mean>0,log2(stats$overlaps/stats$mean),NA_real_))
stats$negative_log10_q <- ifelse(stats$padj>0,-log10(stats$padj),300)
# The June CSV header changed @ into a dot. The earlier Python
# summary split the header at its first dot, dropping that suffix.
# Keep the exported, stored and shortened names side by side.
stats$csv_column <- sub("@adult_DPA$",".adult_DPA",stats$source)
stats$source_column <- sub("[.].*$","",stats$csv_column)
print(subset(stats,archive=="September_B" & source=="GenoLate_down" & target=="DevControl_down"))
write_precise(stats,file.path(out,"earlier_stats.tsv"))

# 2. Recover each of the eight full-peak adult sets. Legacy coordinates
# here used unshifted starts. Histone sets require an appended summit.
# ATAC retains one extra significant row without a summit.
full_sets <- list()
for (assay in c("GenoLate","K27ac","K27me3","ATAC")) {
  d <- subset(reports[[assay]],autosome)
  prefix <- if (assay=="GenoLate") "K119ub" else assay
  for (label in c("up","dn")) {
    name <- paste0(prefix,"_fullpeak_",if (label=="up") "up" else "down")
    full_sets[[name]] <- d[d$label==label,c(bed_key,"row","Summit_Chr")]
  }
}
has_summit <- lapply(full_sets,function(x) x[!is.na(x$Summit_Chr),])
march <- has_summit
march$ATAC_fullpeak_up <- full_sets$ATAC_fullpeak_up
march$ATAC_fullpeak_down <- full_sets$ATAC_fullpeak_down
pairs <- function(x,y) sum(countOverlaps(as_ranges(x),as_ranges(y)))
counts <- do.call(rbind,lapply(names(march),function(a)
  do.call(rbind,lapply(names(march),function(b) data.frame(query=a,target=b,
    recovered_pairs=pairs(march[[a]],march[[b]]),all_rows=nrow(full_sets[[a]]),
    with_summit=nrow(has_summit[[a]]),all_pairs=pairs(full_sets[[a]],full_sets[[b]]),
    with_summit_pairs=pairs(has_summit[[a]],has_summit[[b]]))))))
write_precise(counts,file.path(out,"genome_counts.tsv"))

# 3. The March slot contains the symbol epi_regions rather than its
# records. Test additional same-named summit files in the old analysis
# directory. Keep them distinct from the eight full peaks just scored.
files <- list()
for (assay in c("ATAC","H2AK119ub","K27ac","K27me3")) {
  for (direction in c("up","down")) {
    name <- paste(assay,"summit",direction,sep="_")
    path <- file.path(genome_files,paste0(assay,"_",direction,".bed"))
    march[[name]] <- read_autosomes(path)
    files[[name]] <- data.frame(archive="March",name,path,rows=nrow(march[[name]]))
  }
}
saveRDS(march,file.path(out,"march_sets.rds"))
# The two September exports use the same six masked summit BEDs.
age <- list()
for (name in names(sets$September_A)) {
  path <- file.path(age_files,paste0(name,".bed"))
  age[[name]] <- unmasked(read_autosomes(path),mask)
  files[[name]] <- data.frame(archive="September",name,path,rows=nrow(age[[name]]))
}
paths <- do.call(rbind,files)
paths$sha256 <- vapply(paths$path,digest::digest,character(1),algo="sha256",file=TRUE)
write_precise(paths,file.path(out,"earlier_beds.tsv"))

# 4. For June, extract all 25 interval vectors from the stored
# parameters. For September, calculate from both the saved vectors and
# the surviving BEDs. Test orientation in every cell, including self-pairs.
recount <- function(sets,archive,origin) {
  gr <- lapply(sets,as_ranges)
  index <- expand.grid(source=names(sets),target=names(sets),stringsAsFactors=FALSE)
  do.call(rbind,lapply(seq_len(nrow(index)),function(i) {
    q <- index$source[i]
    t <- index$target[i]
    hits <- countOverlaps(gr[[q]],gr[[t]])
    data.frame(archive,origin,source=q,target=t,n_query=length(hits),
        n_target=length(gr[[t]]),overlaps=sum(hits),any_hit=sum(hits>0))
  }))
}
raw <- rbind(recount(march,"March","candidate"),recount(sets$June,"June","stored"),
       recount(sets$September_A,"September_A","stored"),recount(sets$September_B,"September_B","stored"),
       recount(age,"September_A","candidate"),recount(age,"September_B","candidate"))
print(with(raw,table(archive,origin)))
write_precise(raw,file.path(out,"earlier_recount.tsv"))
cat("Saved",nrow(raw),"independent counts and",nrow(stats),"conditional statistics in",out,"\n")
