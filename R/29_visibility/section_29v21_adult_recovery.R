# 29_visibility/section_29v21_adult_recovery.R
# When more reads map, do they occupy new positions or become newly observable?
# Unit    one paired spot in each reporting subset
# Inputs  29v06 probe outcomes, 29v07 state counts and 29v09/11 fixed adult estimates
# Outputs 29_visibility/tables/ recovery_totals.tsv, mate_contacts.tsv and fixed_positions.tsv
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v21_adult_recovery.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_visibility/tables"
panels <- c("probe","pilot","adult")
read_outcome <- function(panel,name)fread(file.path(out,paste0("mask_",panel,"_",name,".tsv")))

# 29v21.1  Compare the same-read outcomes before pooling biological groups ----
# The first 5,000 reads, complete draw from one control and all
# eight adult draws are nested. Their totals must never be added.
contacts <- totals <- list()
for (type in panels) {
  z <- read_outcome(type,"states")
  from_full <- read_outcome(type,"recovery")[reference=="full"]
  a <- from_full[,.(n=sum(n),also_HQ=sum(also_HQ),missing=sum(missing)),by=contact]
  contacts[[type]] <- a
  h <- z$hard=="autosome_high"
  f <- z$full=="autosome_high"
  stopifnot(sum(z$pairs[f])==sum(a$n),sum(z$pairs[h & f])==sum(a$also_HQ))
  totals[[type]] <- data.table(total=sum(z$pairs),hard=sum(z$pairs[h]),full=sum(z$pairs[f]),
      shared=sum(z$pairs[h & f]),same=sum(z$identical),moved=sum(z$changed),
      lost=sum(z$pairs[h & !f]),gained=sum(z$pairs[f & !h]),
      gained_mate=a[contact %in% c("one_mate","both_mates"),sum(missing)])
}
summary <- rbindlist(totals,idcol="scope")
summary[,hard_pct:=100*hard/total]
summary[,full_pct:=100*full/total]
summary[,mate_pct:=100*gained_mate/gained]
stopifnot(all(summary[,shared==same+moved & full==shared+gained & hard==shared+lost]))
print(summary)
write_precise(summary,file.path(out,"recovery_totals.tsv"))
write_precise(rbindlist(contacts,idcol="scope"),file.path(out,"mate_contacts.tsv"))

# 29v21.2  Put the nine fixed-position effects on the same scale ----
# The first six use paired library-number intervals. For the
# remaining three, the design adjusts for collection. The
# chromosome intervals describe a separate source of variation.
initial <- fread(file.path(out,"mask_adult_effects.tsv"))
positions <- initial[model %in% c("primary_base","joint_loc","acquired","complete") &
       method %in% c("hard","full","full_minus_hard"),.(model,area,method,estimate=adult,
       low=adult_low,high=adult_high,chr_low=adult_chr_low,chr_high=adult_chr_high,
       design="library number")]
within <- fread(file.path(out,"within_mask_adult_effects.tsv"))
genes <- within[test!="gain_ref",.(model=test,area=ifelse(test=="gene_me1","gene","block"),
       method,estimate,low,high,chr_low,chr_high,design="collection")]
all <- rbind(positions,genes)
print(all[method=="full_minus_hard"])
write_precise(all,file.path(out,"fixed_positions.tsv"))
cat("Saved measured recovery totals and",nrow(all),"adult estimates in",out,"\n")
