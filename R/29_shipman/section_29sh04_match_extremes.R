# 29_shipman/section_29sh04_match_extremes.R
# Which genome regions distinguish an H3K27me3-associated profile from a general recovery difference?
# Unit    one eligible 10 kb bin and its stratum in the selected cell line
# Inputs  29sh03 deposited measurements under parental, quadruple and quintuple loss
# Outputs all selection cutoffs, high and low membership, stratum keys and matched weights
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh04_match_extremes.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_shipman/extreme_windows.R")
profiles <- readRDS(file.path(out,"deposited.rds"))
folder <- file.path(out,"matches")
dir.create(folder,showWarnings=FALSE)

# 29sh04.1  Use the first H3K27me3 replicate to assign distant bins ----
# The joint depletion condition has no measured H3K36me3 by MS.
# Start with gene-distant bins to limit transcription-related signal.
# Keep the other H3K27me3 measurement available for a held-out check.
rows <- window_rows(profiles$grid,"intergenic")
far <- profiles$grid[rows]
signals <- cell_profiles(profiles,rows,"QuiKO")
first <- signals$H3K27me3[,1L]
other <- rowMeans(signals$H3K9me3)
selection <- select_extremes(far,first,other)
print(selection$limits)
print(selection$edges)
mass <- selection$weights$adjusted
selected <- cbind(far[,.(row0,chrom,start,end,gc,n_cpg)],first,other,stratum=mass$stratum,
                  high=mass$high,low=mass$low)
example <- selected[high>0][1L]
print(head(selected[stratum==example$stratum & (high+low)>0]))
print(selected[,.(high=sum(high>0),low=sum(low>0),high_mass=sum(high),low_mass=sum(low))])
held <- signals$H3K27me3[,2L]
cat("Held-out H3K27me3 high/low CPM ratio",sum(held*mass$high)/sum(held*mass$low),"\n")
write_precise(selected,file.path(out,"first_matched_bins.tsv.gz"))

# 29sh04.2  Condition on alternate marks without changing the target ----
# Repeat on all valid bins, and separately exclude CpG islands from
# the intergenic set. Match unconditionally or within GC, adjusted,
# and 2 Mb neighborhood strata. Both intergenic definitions make
# genic status constant. Retain it for the all-bin comparison.
choices <- balance <- list()
for (area in regions) {
  rows <- window_rows(profiles$grid,area)
  bins <- profiles$grid[rows]
  for (group in conditions) {
    values <- cell_profiles(profiles,rows,group)
    for (marker in selectors) {
      alternative <- setdiff(selectors,marker)
      average <- rowMeans(values[[alternative]])
      for (index in 1:2) {
        id <- choice_id(area,group,marker,index)
        assignment <- values[[marker]][,index]
        check <- values[[marker]][,3L-index]
        design <- select_extremes(bins,assignment,average)
        saveRDS(design,file.path(folder,paste0(id,".rds")))
        tag <- data.table(region=area,condition=group,selector=marker,rep=index)
        choices[[id]] <- cbind(tag,n=nrow(bins),low_cut=design$limits[1L],high_cut=design$limits[2L],
         low_candidates=sum(design$low),high_candidates=sum(design$high),
         selector_gsm=colnames(values[[marker]])[index],held_gsm=colnames(values[[marker]])[3L-index])
        for (method in adjustments) {
          fitted <- design$weights[[method]]
          high <- fitted$high
          low <- fitted$low
          balance[[paste(id,method)]] <- cbind(tag,match=method,n=nrow(bins),n_high=sum(high>0),
            n_low=sum(low>0),ess_high=1/sum(high^2),ess_low=1/sum(low^2),
            gc_diff=sum((high-low)*bins$gc),cpg_diff=sum((high-low)*bins$n_cpg),
            held_ratio=sum(check*high)/sum(check*low))
        }
        cat(id,"retained",sum(design$weights$adjusted$high>0),"and",
          sum(design$weights$adjusted$low>0),"adjusted windows\n")
      }
    }
  }
}
write_precise(rbindlist(choices),file.path(out,"selectors.tsv"))
write_precise(rbindlist(balance),file.path(out,"matched_support.tsv"))
cat("Saved the full stratum and membership records in",folder,"\n")
