# 65_gst_runs/section_65gd02_nearest_release.R
# Do February and August peak sets assign the same GST direction to a given gene?
# Unit    A reported peak, then a symbol with at least one assigned peak in a release.
# Inputs  66q1 laboratory February table and both complete 65gd01 annotations.
# Outputs 65_gst_runs/tables/gene_releases/{assignments.rds,nearest_choices.tsv.gz,
#         eligibility.tsv,unassigned.tsv,assignment_comparison.tsv}.
# From research/R run
# Rscript 65_gst_runs/section_65gd02_nearest_release.R

suppressPackageStartupMessages(library(data.table))
source("65_gst_runs/gene_releases.R")
experiment <- c("feb_lab","feb_reannot","aug")
example <- "Patj"
reports <- setNames(lapply(experiment,release_peaks),experiment)
definitions <- data.frame(label=paste0("H",1:6),release=c("feb_lab","feb_lab","feb_reannot",
                 "feb_lab","aug","aug"),ties=c("source","position","source","source","source","position"),
                 require_august=c(FALSE,FALSE,FALSE,TRUE,FALSE,FALSE))
write_precise(definitions,file.path(releases_dir,"eligibility.tsv"))

# 1. In February positive mutant Fold indicates a gain. A nonmissing
# symbol is required for annotation, irrespective of significance.
# The nearest peak is defined by its absolute distance to an annotated
# TSS. Many genes have several zero distances.
annotated <- function(d) {
  x <- as.data.table(d)[!is.na(SYMBOL) & nzchar(SYMBOL)]
  x[, distance:=abs(distanceToTSS)]
  x[, up:=FDR<threshold & Fold>0]
  x[, down:=FDR<threshold & Fold<0]
  x[, weight:=2^Conc]
  stopifnot(all(is.finite(x$distance)),all(x$weight>0),all(is.finite(x$weight)))
  x[, nearest:=distance==min(distance),by=SYMBOL]
  x
}
first <- annotated(reports$feb_lab)
print(first[SYMBOL==example & nearest==TRUE,.(source_row,seqnames,start,distance,Fold,FDR)])

# 2. The original rule takes the first tied peak in report order.
# The position rule instead orders by chromosome and then by start.
# Preserve source order if both keys tie.
choose <- function(x,rule) {
  hits <- x[nearest==TRUE]
  if (rule=="position") setorder(hits,seqnames,start,source_row)
  selected <- hits[!duplicated(SYMBOL)]
  selected[,.(gene=SYMBOL,mecp2_nearest_fold=Fold,mecp2_nearest_fdr=FDR,
       GST_peak_chr=seqnames,GST_peak_start=start,GST_peak_end=end,
       GST_annotation=annotation,GST_distance_to_TSS=distanceToTSS,source_row)]
}
position <- choose(first,"position")
print(position[gene==example])

# 3. The FDR of a single peak does not test the weighted average.
# Keep that peak's Fold for the nearest direction. The independent
# any-gain category retains the possibility of a loss elsewhere.
measure <- function(x) {
  x[,.(mecp2_n_peaks=.N,mecp2_n_up=sum(up),mecp2_n_down=sum(down),
       mecp2_mean_fold=mean(Fold),mecp2_weighted_fold=sum(Fold*weight)/sum(weight)),by=.(gene=SYMBOL)]
}
describe <- function(counts,selected) {
  d <- merge(counts,selected,by="gene",sort=TRUE)
  stopifnot(nrow(d)==nrow(counts),!anyDuplicated(d$gene))
  d[,GST_nearest_direction:=fcase(mecp2_nearest_fdr>=threshold,"below_threshold",
          mecp2_nearest_fold>0,"gain",mecp2_nearest_fold<0,"loss",default="zero")]
  d[,GST_any_direction:=fcase(mecp2_n_up>0 & mecp2_n_down>0,"both",mecp2_n_up>0,"gain_only",
                                  mecp2_n_down>0,"loss_only",default="below_threshold")]
  as.data.frame(d)
}

# 4. H4 restricts the joint denominator later. It shares H1's
# peak assignments and whole-gene profiles.
assignments <- choices <- unassigned <- summaries <- list()
for (release in experiment) {
  d <- reports[[release]]
  x <- annotated(d)
  counts <- measure(x)
  absent <- d[!d$source_row %in% x$source_row,]
  unassigned[[release]] <- absent
  source <- describe(counts,choose(x,"source"))
  by_position <- describe(counts,choose(x,"position"))
  stopifnot(identical(source$gene,by_position$gene))
  candidates <- x[nearest==TRUE,.(gene=SYMBOL,source_row,seqnames,start,end,distance,Fold,FDR)]
  candidates[, chosen_source:=source_row %in% source$source_row]
  candidates[, chosen_position:=source_row %in% by_position$source_row]
  choices[[release]] <- candidates
  summaries[[release]] <- data.frame(release,tests=nrow(d),unassigned=nrow(absent),genes=nrow(counts),
      tied=sum(table(candidates$gene)>1L),
      different_peak=sum(source$source_row!=by_position$source_row),
      direction_change=sum(source$GST_nearest_direction!=by_position$GST_nearest_direction),
      gain_source=sum(source$GST_nearest_direction=="gain"),
      gain_position=sum(by_position$GST_nearest_direction=="gain"))
  labels <- definitions[definitions$release==release,]
  for (i in seq_len(nrow(labels)))
    assignments[[labels$label[i]]] <- if (labels$ties[i]=="source") source else by_position
}
summary <- do.call(rbind,summaries)
print(summary)
saveRDS(assignments[definitions$label],file.path(releases_dir,"assignments.rds"))
write_precise(rbindlist(choices,idcol="release"),file.path(releases_dir,"nearest_choices.tsv.gz"))
write_precise(rbindlist(unassigned,idcol="release"),file.path(releases_dir,"unassigned.tsv"))
write_precise(summary,file.path(releases_dir,"assignment_comparison.tsv"))
cat("Saved all six assignment definitions in",releases_dir,"\n")
