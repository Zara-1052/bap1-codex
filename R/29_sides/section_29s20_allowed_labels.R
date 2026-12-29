# 29_sides/section_29s20_allowed_labels.R
# Which other genotype assignments preserve the observed sex and date composition?
# Unit    one complete assignment of 12 H3K36me2 or eight H3K27me3 libraries
# Inputs  02c H3K36me2 origin, 29k02 animal tags, 29r and 29u assay labels, 29h03 library order
# Outputs 29_sides/tables/ label_libraries.tsv, allowed_labels.rds and label_codes.tsv
# From research/R in mariner_env run
# Rscript 29_sides/section_29s20_allowed_labels.R

library(data.table)
setDTthreads(1L)
source("29_sides/flank_panels.R")
source("29_coding/balanced_labels.R")
out <- side_root
k36 <- fread("29_k36/tables/k36_metadata.tsv")[mark=="H3K36me2"][order(condition,rep)]
cohort <- fread("02_chromatin_signals/tables/k36_to_pools.tsv")
me3 <- list(P12=fread("29_raw/tables/precision/raw_early_samples.tsv"),
            adult=fread("29_raw/tables/adult_sources/public_me3.tsv"))

# 29s20.1  Match H3K36me2 by mouse, birth date, sex and assay ----
# Preserve the number of mutants within each sex-by-birth stratum.
# A label vector gives each mutant +1/6 and each control −1/6.
key <- cohort[match(k36$track,track)]
birth <- as.integer(format(as.Date(key$dob),"%y%m%d"))
stopifnot(identical(k36$track,k36_ids),all(k36$tag==key$tag),identical(k36$sex,key$sex),
          identical(k36$condition,key$condition),all(birth==k36$birth_YYMMDD))
alternatives <- list(K36=alternative_labels(k36,c("sex","birth_YYMMDD")))
listing <- list(K36=k36[,.(key=track,tag=as.character(tag),condition,sex,
      stratum=as.character(birth_YYMMDD),order=.I-1L)])
print(k36[,.N,by=.(sex,birth_YYMMDD,condition)])

# 29s20.2  Match H3K27me3 by collection date separately at each age ----
# Replicate labels refer to biological sample order. The adult
# plotted tracks need their established first-two-replicate exchange.
for (age in age_labels) {
  sheet <- me3[[age]][order(condition,rep)]
  tracks <- age_tracks(age)
  stopifnot(all(sheet$rep==rep(1:4,2L)),nrow(sheet)==length(tracks))
  alternatives[[age]] <- alternative_labels(sheet,c("sex","collection_date"))
  listing[[paste0("K27_",age)]] <- sheet[,.(key=tracks,tag=label,condition,sex,
        stratum=as.character(collection_date),order=.I-1L)]
}
labels <- rbindlist(lapply(alternatives,"[[","labels"),idcol="panel")
print(labels[,.(assignments=.N,original=code[original]),by=panel])
stopifnot(all(labels[,.N,by=panel]$N==c(240L,24L,24L)))
write_precise(labels,file.path(out,"label_codes.tsv"))
write_precise(rbindlist(listing,idcol="mark"),file.path(out,"label_libraries.tsv"))
saveRDS(alternatives,file.path(out,"allowed_labels.rds"))
cat("Saved all",nrow(labels),"allowed assignments in",out,"\n")
