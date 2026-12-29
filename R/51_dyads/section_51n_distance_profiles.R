# 51_dyads/section_51n_distance_profiles.R
# Is the spatial sign change specific to 5hmCG, its share or the sum?
# Unit: a supported element or site within a band and pool choice.
# Inputs: 51m chromosome sums and 51f state ratios.
# Outputs: 51_dyads/tables/distance_{libraries,summary}.tsv.gz.
# Working directory: research/R
# Rscript 51_dyads/section_51n_distance_profiles.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "51_dyads/tables"
distance <- "51_dyads/distance"
index <- read.delim(file.path(tables,"radial_inputs.tsv"))
data.table::setDTthreads(2L)
keys <- c("panel","band","lo","hi","mode","mask")
fields <- c("m0","h0","m1","h1","mm","mh","hm","hh")

# 1. Normalize after combining chromosomes. Each denominator is
# either the number of supported loci or their total site occurrences.
pieces <- lapply(seq_len(nrow(index)),function(i) {
  file <- file.path(distance,paste0(index$chrom[i],".tsv.gz"))
  stopifnot(digest::digest(file=file,algo="sha256")==index$sums[i])
  data.table::fread(file,data.table=FALSE)
})
totals <- bind_rows(pieces) %>% group_by(across(all_of(c(keys,"fold")))) %>%
   summarise(across(all_of(c("n","n_sites","denom",fields)),sum),.groups="drop")
values <- as.data.frame(as.matrix(totals[fields])/totals$denom)

# 2. A ratio of mean products weights the same positions at both
# stages of the comparison. S denotes M+H, not all modified calls.
# The cycle is zero when the three estimated log ratios are additive.
score <- function(x) {
  s0 <- x$m0+x$h0
  s1 <- x$m1+x$h1
  ss <- x$mm+x$mh+x$hm+x$hh
  stopifnot(min(s0,s1,ss,x$mh,x$hm,s1-ss,s0-ss)>0)
  with(x,data.frame(ctrl_S=100*s0,mut_S=100*s1,ctrl_M=m0*100,ctrl_H=h0*100,mut_M=m1*100,mut_H=h1*100,
         M=(m1-m0)*100,H=(h1-h0)*100,S=(s1-s0)*100,share=100*(mh-hm)/ss,
         HU=100*(h1-h0+hm-mh),HM=100*(mh-hm),log_HM=log2(mh/hm),
         log_SU=log2((s1-ss)/(s0-ss)),cycle=log2((h1-mh-hh)/(h0-hm-hh))-
           log2((m1-mm-hm)/(m0-mm-mh))-log2(mh/hm)))
}
scores <- score(values)
measures <- names(scores)
result <- bind_cols(totals,scores)
stopifnot(max(abs(result$HU+result$HM-result$H))<1e-9)

# 3. Estimate sample uncertainty from four sex- and batch-matched
# differences. For nonlinear summaries the average paired contrast
# need not equal the pooled contrast, so retain both columns.
matched <- result %>% filter(fold %in% c("F1","F2","M1","M2"))
stopifnot(all(count(matched,across(all_of(keys)),name="pairs")$pairs==4))
terms <- list(paired=mean,lo=function(v) mean(v)-qt(.975,3)*sd(v)/2,
              hi=function(v) mean(v)+qt(.975,3)*sd(v)/2,min=min,max=max)
uncertainty <- matched %>% group_by(across(all_of(keys))) %>%
   summarise(across(all_of(measures),terms,.names="{.col}_{.fn}"),.groups="drop")
curve <- inner_join(filter(result,fold=="all"),uncertainty,by=keys,relationship="one-to-one")
print(filter(curve,panel=="atac_loss",mode=="locus",mask=="wide") %>%
      arrange(lo,hi) %>% dplyr::select(band,n,n_sites,M,H,S,log_HM,log_HM_lo,log_HM_hi,log_SU,cycle))

# 4. Confirm that directly accumulated M,H products recover the
# independent 51f calculation in both primary windows.
prior <- read.delim(file.path(tables,"state_ratios.tsv")) %>%
  filter(stage=="adult",position!="gap") %>% dplyr::select(panel,position,H_M,S_U,from_H_M,from_H_U)
check <- inner_join(filter(curve,mask=="original",mode=="locus"),prior,
       by=c("panel","band"="position"),relationship="one-to-one")
stopifnot(nrow(check)==2*n_distinct(curve$panel),max(abs(check$log_HM-check$H_M))<1e-6,
          max(abs(check$log_SU-check$S_U))<1e-6,max(abs(check$HM-check$from_H_M))<1e-6,
          max(abs(check$HU-check$from_H_U))<1e-6)
saveRDS(list(libraries=result,summary=curve),file.path(tables,"distance.rds"))
write_precise(result,file.path(tables,"distance_libraries.tsv.gz"),10)
write_precise(curve,file.path(tables,"distance_summary.tsv.gz"),10)
cat("Matched all",nrow(check),"primary windows. Saved distance tables in",tables,"\n")
