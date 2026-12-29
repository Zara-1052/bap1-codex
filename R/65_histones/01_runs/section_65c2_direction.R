# 65_histones/01_runs/section_65c2_direction.R
# Does positive Fold mean higher signal in mutants in each headerless release?
# Unit    A summit window matched to one headed full-peak interval of the same mark.
# Inputs  65c reports.rds and run_paths.tsv.
# Outputs 65_histones/01_runs/tables/{v_direction,direction_strict,same_windows}.tsv
#         and row-level overlaps, discarded matches and group changes.
# From research/R in mariner_env run   Rscript 65_histones/01_runs/section_65c2_direction.R

suppressPackageStartupMessages(library(GenomicRanges))
source("shared/precision.R")
source("64_atac/peak_intervals.R")
folder <- "65_histones/01_runs/tables"
reports <- readRDS(file.path(folder,"reports.rds"))
runs <- read.delim(file.path(folder,"run_paths.tsv"))
data.table::setDTthreads(1L)
named <- setNames(reports,runs$review)
pairs <- read.table(text="
headerless headed
adult_ub_401_v2 adult_ub_full
adult_ub_401_original adult_ub_full
adult_ub_401_v3 adult_ub_full
p12_ub_401_aug25 p12_ub_full_250823
p12_ub_401_may25 p12_ub_full_250823
adult_ac_401 adult_ac_full
p12_ac_401_aug25 p12_ac_full_261031
p12_ac_401_may25 p12_ac_full_261031
adult_me3_401 adult_me3_full
p12_me3_401_aug25CT p12_me3_full_261031
p12_me3_401_may25 p12_me3_full_261031
",header=TRUE)

# 1. Recreate the as-written, half-open overlap used in the
# independent check. When several peaks overlap one window,
# bioframe first returns peaks starting inside the window, then
# a covering peak that starts earlier. Preserve discarded matches.
compare_direction <- function(window,peak,shift=0L) {
  a <- named[[window]]$data
  b <- named[[peak]]$data
  stopifnot(!named[[window]]$headed,identical(named[[peak]]$concentration,c("Conc_mut","Conc_ctrl")))
  a$start <- a$start-shift
  left <- bed_ranges(a)
  right <- bed_ranges(b)
  chromosomes <- union(seqlevels(left),seqlevels(right))
  seqlevels(left) <- chromosomes
  seqlevels(right) <- chromosomes
  hits <- GenomicRanges::findOverlaps(left,right,ignore.strand=TRUE)
  i <- queryHits(hits)
  j <- subjectHits(hits)
  order <- order(i,b$start[j]<a$start[i],b$start[j],b$end[j])
  i <- i[order]
  j <- j[order]
  keeper <- !duplicated(a$coordinate[i])
  support <- tabulate(i,nbins=nrow(a))
  linked <- data.frame(window,peak,shift,window_row=a$row[i],full_row=b$row[j],
                       matches=support[i],retained=keeper)
  unmatched <- data.frame(window=rep(window,sum(support==0L)),peak=rep(peak,sum(support==0L)),
      shift=rep(shift,sum(support==0L)),a[support==0L,c("row","coordinate")])
  i <- i[keeper]
  j <- j[keeper]
  both <- a$significant[i] & b$significant[j]
  agrees <- function(x) {
    use <- x$significant
    if (!any(use)) return(NA_real_)
    mean(sign(x$Fold[use])==sign(x$A[use]-x$B[use]))
  }
  summary <- data.frame(headerless=window,headed=peak,foldsign_vs_concdiff_headed=agrees(b),
     foldsign_vs_concAminusB_headerless=agrees(a),n_overlap=length(i),
     r_fold=cor(a$Fold[i],b$Fold[j]),n_both_sig=sum(both),
     sign_agree_both_sig=if (any(both)) mean(sign(a$Fold[i[both]])==sign(b$Fold[j[both]])) else NA_real_,
     ambiguous=sum(support>1),absent=sum(support==0L))
  list(summary=summary,pairs=linked,absent=unmatched)
}
first <- compare_direction("adult_ub_401_v2","adult_ub_full")
print(first$summary)
print(head(subset(first$pairs,matches>1L)))

# 2. Compare every proposed match. Separately convert one-based
# closed summit starts to BED start-1 while preserving the source
# full BED starts. The May groupings are evaluated separately.
results <- links <- missing <- list()
for (shift in 0:1) {
  measures <- list()
  for (i in seq_len(nrow(pairs))) {
    name <- paste(shift,pairs$headerless[i])
    d <- if (shift==0 && i==1L) first else
       compare_direction(pairs$headerless[i],pairs$headed[i],shift)
    measures[[i]] <- d$summary
    links[[name]] <- d$pairs
    missing[[name]] <- d$absent
  }
  label <- if (shift==0L) "v_direction.tsv" else "direction_strict.tsv"
  print(do.call(rbind,measures)[c("headerless","n_overlap","r_fold","n_both_sig")])
  write_precise(do.call(rbind,measures),file.path(folder,label))
}
write_precise(do.call(rbind,links),file.path(folder,"direction_pairs.tsv.gz"))
write_precise(do.call(rbind,missing),file.path(folder,"direction_unmatched.tsv.gz"))

# 3. Same genomic windows and the same overall concentration
# with different group means suggest an assignment change. Do
# not infer genotype from the column order alone.
test <- list(c("p12_me3_early_2025-05","p12_me3_08052025_CT"),
             c("p12_ub_early_2025-05","p12_ub_08052025"),
             c("p12_ub_08052025","p12_ub_261008_originaldb"),
             c("p12_ac_early_2025-05","p12_ac_08052025"))
comparisons <- identities <- list()
for (p in test) {
  a <- reports[[p[1]]]$data
  b <- reports[[p[2]]]$data
  stopifnot(!anyDuplicated(a$coordinate),!anyDuplicated(b$coordinate))
  names <- union(a$coordinate,b$coordinate)
  ja <- match(names,a$coordinate)
  jb <- match(names,b$coordinate)
  identities[[p[1]]] <- data.frame(first=p[1],second=p[2],coordinate=names,
          row_first=a$row[ja],row_second=b$row[jb])
  valid <- !is.na(ja) & !is.na(jb)
  for (col in c("Conc","A","B","Fold")) {
    x <- a[[col]][ja[valid]]
    y <- b[[col]][jb[valid]]
    comparisons[[paste(p[1],col)]] <- data.frame(first=p[1],second=p[2],field=col,
           first_n=nrow(a),second_n=nrow(b),shared=length(x),
           first_sig=sum(a$significant),second_sig=sum(b$significant),
           first_q=min(a$FDR),second_q=min(b$FDR),
           maximum=max(abs(x-y)),median=median(abs(x-y)),r=cor(x,y))
  }
}
comparison <- do.call(rbind,comparisons)
print(subset(comparison,field %in% c("Conc","Fold")))
write_precise(comparison,file.path(folder,"same_windows.tsv"))
write_precise(do.call(rbind,identities),file.path(folder,"window_matches.tsv.gz"))
cat("Saved all overlaps and four paired comparisons in",folder,"\n")
