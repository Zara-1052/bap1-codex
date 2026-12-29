# 68_pairs/section_68nd01_high_and_low.R
# Without fitting a slope, is there less H on the side with the higher TET score?
# Unit: one high-low pair of groups within a window, or two strands of one CpG.
# Inputs: 68ns01 linked chromosome records and 53d score arrays.
# Outputs: tables/pairs_chrom.tsv.gz and one inspectable chr14 loss comparison.
# Working directory: research/R
# Rscript 68_pairs/section_68nd01_high_and_low.R

source("68_pairs/direct_pairs.R")
profile <- read_preferences()
dir.create(pair_tables,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
sets <- nano_screens[nano_screens$group %in% main_groups,]

# 1. At the same positions as 68nm01 compare strands ordered by
# TET sequence preference. A positive gap means high minus low.
d <- linked_chrom("chr14")
i <- which(eligible_cpgs(d,"primary",profile) & d$masks[d$region,"loss_11"])
raw <- observed_strands(d$raw,i,"CBM2")
tm <- sequence_matrix(profile,d$words[i],"strand")[,"TM"]
pairs <- strand_pairs(tm,raw$plus[,fields],raw$minus[,fields],d$region[i])
strong <- i[abs(tm)>=1]
example <- data.frame(chrom="chr14",pos=d$pos[strong],tile=d$start[d$region[strong]],delta_TM=tm[abs(tm)>=1],
   weight=pairs$weights,H_high=pairs$high[,"H"],H_low=pairs$low[,"H"],
   T_high=pairs$high[,"T"],T_low=pairs$low[,"T"])
print(head(example))
write_precise(example,file.path(pair_tables,"loss_example.tsv"))
rm(d)

# 2. Repeat with the other scores, and with distinct dyads instead
# of strands. A TET score 21 bases away keeps nearby sequence as a
# control without assigning that score to the central reaction.
chromosome_pairs <- function(chr) {
  d <- linked_chrom(chr)
  usable <- eligible_cpgs(d,"primary",profile)
  out <- list()
  for (j in seq_len(nrow(sets))) {
    idx <- which(usable & d$masks[d$region,sets$mask[j]])
    if (!length(idx)) next
    g <- d$region[idx]
    for (sample in mouse_ids) {
      obs <- observed_strands(d$raw,idx,sample)
      plus <- obs$plus[,fields,drop=FALSE]
      minus <- obs$minus[,fields,drop=FALSE]
      for (kind in c("dyad","strand")) {
        scores <- sequence_matrix(profile,d$words[idx],kind)
        shifted <- sequence_matrix(profile,d$shift[idx],kind)[,"TM"]
        scores <- cbind(scores[,1:6],shifted_TM=shifted)
        for (feature in pair_features) {
          x <- scores[,feature]
          match_sites <- if (kind=="dyad") dyad_pairs else strand_pairs
          pair <- match_sites(x,plus,minus,g)
          if (is.null(pair)) next
          values <- pair_totals(pair,g)
          stopifnot(all(is.finite(values)))
          out[[length(out)+1L]] <- data.frame(chrom=chr,group=sets$group[j],split=sets$split[j],
                      sample,kind,feature,as.list(values),check.names=FALSE)
        }
      }
    }
  }
  cat(chr,length(out),"pairs of high and low summaries\n")
  dplyr::bind_rows(out)
}
results <- parallel::mclapply(autosomes,chromosome_pairs,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.data.frame,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",results[[bad[1]]])
rows <- dplyr::bind_rows(results)
stopifnot(all(with(rows,H_greater+H_equal+H_less==pairs & T_greater+T_equal+T_less==pairs)))
write_precise(rows,file.path(pair_tables,"pairs_chrom.tsv.gz"))
cat("Saved",nrow(rows),"comparisons in",pair_tables,"\n")
