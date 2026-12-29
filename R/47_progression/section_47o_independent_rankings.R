# 47_progression/section_47o_independent_rankings.R
# Which other measurements can order the same genes independently?
# Unit: a matched coding body in two normal acetylation studies.
# Inputs: 47c measurements, 47d DNA, 47l matched genes, 06a and 08a.
# Outputs: 47_progression/tables/signal_validation.tsv.gz, rankings.rds,
# matched_dna.rds and adult_pool_test.tsv.gz. Working directory: research/R
# Rscript 47_progression/section_47o_independent_rankings.R

suppressPackageStartupMessages(library(dplyr))
source("shared/decimal_input.R")
source("shared/precision.R")
source("47_progression/measurements.R")
tables <- "47_progression/tables"
keys <- c("chrom","start","end","name")
offset <- .01
g <- tsv_decimal(file.path(tables,"switch_genes.tsv.gz"))
signal <- tsv_decimal(file.path(tables,"independent_measurements.tsv.gz"))
stopifnot(!anyDuplicated(signal[c("panel","id")]))
data.table::setDTthreads(2L)

# 1. The full coding body in the independent measurement includes the
# last base of the released gene. Preserve the P20 and P21 rankings,
# then compare them with input alone, other ages, interiors and flanks.
region_signal <- function(region) {
  selected <- filter(signal,panel==region)
  selected[match(g$id,selected$id),]
}
body <- region_signal("genes")
inside <- region_signal("inner")
stopifnot(all(body$clean),all(body$chrom==g$chrom),all(g$start==body$start),all(g$end+1==body$end))
score <- function(x) log2(x+offset)
P20 <- score(body$P20_IP)
P21 <- score(body$P21_IP)
P21input <- score(body$P21_input)
P21ratio <- P21-P21input
P7ratio <- score(body$P7_IP)-score(body$P7_input)
P20inner <- score(inside$P20_IP)
P21inner <- score(inside$P21_IP)-score(inside$P21_input)
P20tss <- score(region_signal("tss")$P20_IP)
P20around <- score((region_signal("left")$P20_IP+region_signal("right")$P20_IP)/2)
P21minus7 <- P21ratio-P7ratio
references <- data.frame(P20,P21,P21ratio,P7ratio,P21input,P20inner,P21inner,P20tss,P20around,P21minus7)
print(colSums(is.na(references)))
stopifnot(max(abs(g$d14-P20))<1e-6)

# 2. Adult moderated arcsine calls come from the rounded pool fractions.
# Reattach source rows by the full laboratory key. The alternative call
# uses both adult q-values. Direction always comes from the signed effect.
source_rows <- tsv_decimal("06_reported_regions/historical/adult_genes.tsv.gz",keys) %>%
  mutate(source_idx=row_number()-1L)
adult_models <- tsv_decimal("08_pool_models/historical/adult_genes_rounded_models.tsv.gz",
                           c("source_idx","method","mark","q")) %>%
  filter(method=="arcsine") %>% tidyr::pivot_wider(id_cols=source_idx,names_from=mark,values_from=q)
matched <- g[c("id",keys)] %>% left_join(source_rows,by=keys,relationship="one-to-one") %>%
  left_join(adult_models,by="source_idx",relationship="one-to-one") %>%
  mutate(adult_pool_both=!is.na(mc) & !is.na(hmc) & mc<.05 & hmc<.05)
stopifnot(all(matched$source_idx %in% adult_models$source_idx),identical(g$id,matched$id))
print(table(release=g$adult_both,pool=matched$adult_pool_both))
write_precise(matched,file.path(tables,"adult_pool_test.tsv.gz"))
validation <- data.frame(id=g$id,references,g[c("early_class","secondary_class")],
                         adult_pool_both=matched$adult_pool_both)
write_precise(validation,file.path(tables,"signal_validation.tsv.gz"))
rankings <- data.frame(g,references,adult_pool_both=matched$adult_pool_both)
saveRDS(rankings,file.path(tables,"rankings.rds"))

# 3. Reorder the unrounded DNA measurements by gene ID. The share is
# only evaluated for positive totals. Later means further require at
# least 20% total in every pool.
coding <- readRDS("47_progression/measurements/genes.rds")
index <- match(g$id,coding$regions$id)
stopifnot(!anyNA(index),identical(g$id,coding$regions$id[index]))
mc <- coding$mc[index,]
hmc <- coding$hmc[index,]
total <- mc+hmc
share <- matrix(NA_real_,nrow(total),ncol(total),dimnames=dimnames(total))
share[total>0] <- 100*hmc[total>0]/total[total>0]
passes <- rowSums(total>=20)==ncol(total)
cat(sum(total==0),"pool values have no assigned modification.",sum(passes),"genes pass the share rule.\n")
measurements <- list(mc=mc,hmc=hmc,total=total,share=share)
for (metric in c("mc","hmc","total")) {
  effect <- age_contrasts(measurements[[metric]])
  stopifnot(all(abs(effect$y-g[[paste0("P12_",metric,"_common")]])<1e-6),
            all(abs(effect$a-g[[paste0("adult_",metric,"_common")]])<1e-6))
}
saveRDS(list(id=g$id,measurements=measurements,share_ok=passes),file.path(tables,"matched_dna.rds"))
cat("Independent rankings and DNA for",nrow(g),"genes in",tables,"\n")
