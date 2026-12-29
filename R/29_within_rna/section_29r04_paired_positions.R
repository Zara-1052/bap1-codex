# 29_within_rna/section_29r04_paired_positions.R
# How much of the original high-versus-low comparison can RNA measure?
# Unit    A pair of internal positions in one expressed long gene and split.
# Inputs  29c15–17 chromatin responses and nominated pairs, 29r01 intronic spans.
# Outputs 29_within_rna/tables/within_rna_{weights,support,balance},
#         all nomination and eligibility decisions, and chromosome draws.
# From research/R in mariner_env run
# Rscript 29_within_rna/section_29r04_paired_positions.R

library(data.table)
setDTthreads(1L)
source("29_within_rna/position_weights.R")
out <- "29_within_rna/tables"
d <- readRDS("29_coding/tables/profiles_initial_map30.rds")$blocks
blocks <- fread(file.path(out,"within_rna_blocks.tsv.gz"))
stopifnot(identical(blocks$id,d$id),identical(blocks$block,d$block))
cutoffs <- c(5000L,10000L,15000L)

# 29r04.1  Locate the same high and low positions as in chromatin ----
# Reuse the original nomination in each split before inspecting
# the RNA. Selection concerns the larger mutant response within a gene.
# It does not require either position to show a gain in absolute terms.
assignments <- list(k36=nominated_pairs(d,"k36"),me1=nominated_pairs(d,"me1"))
example <- assignments$k36[1L]
print(example[,.(id,split,high,low,weight,selected_gap,held_gap)])
print(blocks[c(example$h,example$l),.(id,name,chrom,strand,block,start,end,bp,intron_bp)])
for (driver in names(assignments)) {
  x <- assignments[[driver]]
  x[,high_intron_bp:=blocks$intron_bp[h]]
  x[,low_intron_bp:=blocks$intron_bp[l]]
  x[,usable_bp:=pmin(high_intron_bp,low_intron_bp)]
  for (limit in cutoffs) x[,(paste0("keep_",limit)):=usable_bp>=limit]
  write_precise(x,file.path(out,paste0("nominations_",driver,".tsv.gz")))
}

# 29r04.2  Require 10 kb of usable intron on both sides ----
# A pair passes solely by annotation length. Reweight the surviving
# genes separately within each split, then average the 36 or 2 splits.
# The two columns must give the same total weight to the same gene.
primary <- supported_positions(d,blocks,assignments$k36,10000L)
print(head(primary$support))
print(gene_terms(d,primary$w)$genes[id==example$id])

# 29r04.3  Repeat at 5 and 15 kb and preserve the post-filter balance ----
weights <- support <- balance <- list()
for (driver in names(assignments)) for (limit in cutoffs) {
  stamp <- data.table(driver=driver,minimum_bp=limit)
  trial <- supported_positions(d,blocks,assignments[[driver]],limit)
  if (!is.null(trial$failure)) {
    print(cbind(stamp,trial$failure))
    stop("Inadequate intronic support in an assignment")
  }
  weights[[length(weights)+1L]] <- cbind(compact_weights(d,trial$w),stamp)
  support[[length(support)+1L]] <- cbind(stamp,trial$support)
  balance[[length(balance)+1L]] <- cbind(stamp,position_balance(d,trial$w))
}
kept <- rbindlist(weights)
details <- rbindlist(support)
print(kept[,.(genes=uniqueN(id),blocks=.N),by=.(driver,minimum_bp)])
print(details[,.(smallest=min(n),largest=max(n),retained=mean(retained),
                 selection=mean(assigned),held_out=mean(held)),by=.(driver,minimum_bp)])
write_precise(kept,file.path(out,"within_rna_weights.tsv.gz"))
write_precise(details,file.path(out,"within_rna_support.tsv"))
write_precise(rbindlist(balance),file.path(out,"within_rna_balance.tsv"))
draws <- chromosome_draws(d$chrom,seed=878839L,draws=3000L)
write_precise(as.data.table(draws),file.path(out,"chromosome_draws.tsv.gz"))
cat("Saved",nrow(details),"split-specific estimates of support in",out,"\n")
