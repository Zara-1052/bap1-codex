# 53_sequence/section_53o_paired_estimates.R
# Do the paired data reject a common proportional or odds shift?
# Unit: a ratio of sums over same-window, opposite-sample products.
# Inputs: 53m laboratory and 53n cortical chromosome totals.
# Outputs: 53_sequence/tables/pairs_{main,strong,depth5,external}*.tsv*,
# pairs_gene_ends.tsv.gz and pairs_gene_end_changes.tsv.gz.
# Working directory: research/R
# Rscript 53_sequence/section_53o_paired_estimates.R

suppressPackageStartupMessages(library(dplyr))
source("53_sequence/sequence_pairs.R")
source("53_sequence/pair_effects.R")
tables <- "53_sequence/tables"
modes <- c("main","depth5","strong","external")
data.table::setDTthreads(1L)
read_sums <- function(file) data.table::fread(file.path(tables,file),sep="\t",na.strings="NA",
      colClasses=c(split="character"),data.table=FALSE)

# 1. Trace the total-versus-unmodified odds contrast for the primary
# laboratory model. Sum the two opposite assignments' mean cross-products
# across windows before taking a log ratio. Each omission recomputes it.
main <- read_sums("pairs_main_chrom.tsv.gz")
example <- filter(main,group=="all",feature=="A",contrast=="adult",split=="00")
print(example %>% select(chrom,windows,high,low,pairs,odds_TU_p,odds_TU_q))
print(log2(sum(example$odds_TU_p)/sum(example$odds_TU_q)))

# 2. Require 100 contributing windows in every screen and 40 after any
# one chromosome deletion. Report any unsupported denominator separately.
reference <- list()
for (method in modes) {
  data <- read_sums(paste0("pairs_",method,"_chrom.tsv.gz"))
  stopifnot(all(data$method==method),setequal(data$chrom,autosomes))
  out <- summarize_pairs(data)
  prefix <- file.path(tables,paste0("pairs_",method))
  write_precise(out$estimates,paste0(prefix,".tsv.gz"))
  write_precise(out$assignments,paste0(prefix,"_by_split.tsv.gz"))
  write_precise(out$unsupported,paste0(prefix,"_unsupported.tsv"))
  print(out$unsupported)
  print(out$estimates %>% filter(group=="all",feature=="A",design=="main",
        contrast %in% c("adult","Li39","Gu_a1"),measure %in% c("T_difference","odds_TU","odds_HM")) %>%
        select(method,contrast,measure,value,lo,hi,windows_min))
  reference[[method]] <- filter(out$estimates,group %in% c("P20_low","P20_high"))
  cat(method,nrow(out$estimates),"measurements,",nrow(out$unsupported),"omissions\n")
}

# 3. Isolate the optional final-base restoration in P20 classifications.
ends <- bind_rows(lapply(c("pairs_ends_chrom.tsv.gz","pairs_external_ends_chrom.tsv.gz"),
                     function(file) summarize_pairs(read_sums(file))$estimates))
ends$group <- sub("_restored$","",ends$group)
write_precise(ends,file.path(tables,"pairs_gene_ends.tsv.gz"))
comparison <- inner_join(bind_rows(reference),ends,by=c(pair_key,"measure"),relationship="one-to-one",
                          suffix=c("_old","_new")) %>% mutate(delta=value_new-value_old,
     sign_change=sign(value_new)!=sign(value_old),
     interval_change=(lo_new>0)!=(lo_old>0) | (hi_new<0)!=(hi_old<0))
stopifnot(nrow(comparison)==nrow(ends),nrow(ends)==nrow(bind_rows(reference)))
write_precise(comparison,file.path(tables,"pairs_gene_end_changes.tsv.gz"))
print(comparison %>% group_by(method) %>% summarise(signs=sum(sign_change),intervals=sum(interval_change)))
cat("Saved pair estimates and separate gene endpoint checks in",tables,"\n")
