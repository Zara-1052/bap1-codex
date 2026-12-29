# 27_esc/section_27m_telomeric_reads.R
# Could a repeated sequence identified as an adapter account for the
# active-site result? Remove possible telomere-associated windows
# without selecting new ones or claiming to restore discarded bases.
# Unit: one 50 kb window, or a fixed weighted response with and without it.
# Inputs: mm10 reference, 27d adapter calls, 27i windows and 27j weights.
# Outputs: tables/telomeres/ genomic repeat counts, coverage and effects.
# Optional results after 27x1 go to tables/thirteen with BAP1_CONWAY_COVERAGE=13.
# Working directory: research/R
# Rscript 27_esc/section_27m_telomeric_reads.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("27_esc/esc_panels.R")
source("27_esc/esc_assignments.R")
source("27_esc/esc_effects.R")
# The reported series used 14 profiles. The 27x1 contingency has
# 13 measured profiles, of which 12 belong to complete pairs.
coverage <- as.integer(Sys.getenv("BAP1_CONWAY_COVERAGE", "14"))
stopifnot(coverage %in% c(13L, 14L))
root <- if (coverage == 13L) "27_esc/tables/thirteen" else "27_esc/tables"
metadata <- file.path(root, "calibration/ev_metadata.rds")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
fasta <- file.path(work,"reference_data/mm10.fa")
sizes <- fread(paste0(fasta,".fai"),header=FALSE)
out <- file.path(root,"telomeres")
dir.create(out,showWarnings=FALSE)
adapters <- fread(file.path(root,"sampling/conway_ev_trim.tsv"))
panel <- esc_panel(metadata=metadata)
fits <- readRDS(file.path(root,"selection/conway_ev_50_all_averages.rds"))
choices <- esc_choices(panel)
original <- fread(file.path(root,"effects/conway_ev_50_all_effects.tsv.gz"))
motifs <- c("TTAGGGTTAGGG","CCCTAACCCTAA")
margin <- 1000L
terminal_bp <- 1000000L
tests <- data.table(selection=c("active_upper","active_all","active_all","intergenic_upper"),
                    model=c("local","local","no_ub","local"))
print(adapters[repeat1==TRUE | repeat2==TRUE,.(run_accession,mark,rep,cell,repeat1,repeat2)])

# 27m.1  Count nonoverlapping copies of each double repeat ----
# Search a chromosome once, then restart the nonoverlapping count at
# each interval's own left boundary. A run of three repeats holds two
# overlapping matches but only one nonoverlapping double repeat.
nonoverlap <- function(starts,window_left,window_end,width) {
  index <- findInterval(window_left,starts,left.open=TRUE)+1L
  last <- findInterval(window_end-width,starts)
  total <- integer(length(index))
  while(any(index<=last)) {
    use <- which(index<=last)
    total[use] <- total[use]+1L
    after <- starts[index[use]]+width
    index[use] <- findInterval(after,starts,left.open=TRUE)+1L
  }
  total
}
windows <- panel$sites[,.(chrom,start,end,row)]
windows[,`:=`(telomere_pairs=0L,terminal=FALSE)]
for (chr in unique(windows$chrom)) {
  n <- sizes[V1==chr,V2]
  bases <- Rsamtools::scanFa(fasta,param=GenomicRanges::GRanges(chr,IRanges::IRanges(1L,n)))[[1L]]
  index <- which(windows$chrom==chr)
  left <- pmax(windows$start[index]-margin,0L)
  end <- pmin(windows$end[index]+margin,n)
  counts <- integer(length(index))
  for (pattern in motifs) {
    hits <- Biostrings::matchPattern(pattern,bases,fixed=TRUE)
    starts <- IRanges::start(hits)-1L
    counts <- counts+nonoverlap(starts,left,end,nchar(pattern))
  }
  windows[index,telomere_pairs:=counts]
  windows[index,terminal:=start<terminal_bp | end>n-terminal_bp]
  cat(chr,sum(counts),"double repeats in expanded windows\n")
}
windows[,retained:=telomere_pairs==0L & !terminal]
print(windows[, .N,by=.(terminal,retained)])
write_precise(windows,file.path(out,"conway_trim_regions.tsv.gz"))

# 27m.2  Keep pre-existing weights and renormalize each arm ----
# Use all 19 chromosome omissions, with the same omitted chromosome
# for the full and restricted comparison. Subtract the two estimates
# within each omission before forming an interval for the difference.
chroms <- paste0("chr",1:19)
evaluate <- function(w) {
  raw <- panel$counts
  summarize <- function(signal,ratio) {
    hi <- group_means(signal,w[,1L],panel$sites$chrom,chroms)
    lo <- group_means(signal,w[,2L],panel$sites$chrom,chroms)
    panel_changes(panel,if(ratio) log2(hi/lo) else hi-lo)
  }
  list(ratio=summarize(raw,TRUE),meanlog=summarize(panel$log,FALSE))
}
effects <- support <- list()
for (i in seq_len(nrow(tests))) {
  rule <- tests[i]
  w <- fits[[paste(rule$selection,rule$model)]]$weights
  selected <- choices[[rule$selection]]
  stopifnot(all(rowSums(w)[!selected]==0))
  subset <- w*windows$retained
  mass <- colSums(subset)
  kept <- sweep(subset,2L,mass,"/")
  effective <- 1/colSums(kept^2)
  stopifnot(min(mass)>.15,min(effective)>20,max(rowsum(kept,windows$chrom))<.8)
  support[[i]] <- cbind(rule,eligible=sum(selected),retained=sum(selected & windows$retained),
                        retained_fraction_high=mass[1L],retained_fraction_low=mass[2L],
                        effective_high=effective[1L],effective_low=effective[2L])
  both <- list(all=evaluate(w),repeat_free=evaluate(kept))
  for (metric in names(both$all)) {
    for (assay_name in names(both$all[[metric]])) {
      before <- both$all[[metric]][[assay_name]]
      after <- both$repeat_free[[metric]][[assay_name]]
      for (comparison in colnames(before)) {
        ref <- original[selection==rule$selection & model==rule$model &
                         summary==metric & mark==assay_name & contrast==comparison]
        a <- before[,comparison]
        b <- after[,comparison]
        stopifnot(nrow(ref)==1L,abs(ref$estimate-a[1L])<1e-8)
        for (condition in c("all","repeat_free","change")) {
          y <- switch(condition,all=a,repeat_free=b,change=b-a)
          ci <- omission_bounds(y[1L],y[-1L])
          effects[[paste(i,metric,assay_name,comparison,condition)]] <- cbind(rule,
             data.table(area=if(condition=="all") "all" else "repeat_free",summary=metric,
               assay=assay_name,outcome=comparison,reference=if(condition=="change") "all" else "none",
               estimate=y[1L],low=ci[1L],high=ci[2L],min_delete=min(y[-1L]),max_delete=max(y[-1L])))
        }
      }
    }
  }
}
values <- rbindlist(effects)
print(values[assay=="tri" & outcome=="EV" & summary=="ratio"])
write_precise(values,file.path(out,"conway_ev_mask_effects.tsv"))
write_precise(rbindlist(support),file.path(out,"conway_ev_mask_support.tsv"))
cat("Saved the telomere sensitivity in",out,"\n")
