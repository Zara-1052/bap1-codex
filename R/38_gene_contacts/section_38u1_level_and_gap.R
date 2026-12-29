# 38_gene_contacts/section_38u1_level_and_gap.R
# Does Bap1 loss narrow the gap between genes while widening it inside them?
# Unit  an adult pool mean or one signed change per gene
# Inputs  38h1–3 P20 acetylation assignments, DNA levels and matched groups
# Outputs  tables/synthesis/contrast_{levels,fifths,terms,high,table,groups,
#          support}.tsv
# Working directory  research/R
# Rscript 38_gene_contacts/section_38u1_level_and_gap.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
input <- "38_gene_contacts/tables"
out <- file.path(input,"synthesis")
dir.create(out,showWarnings=FALSE)
lookup <- fread(file.path(input,"libraries.tsv"))[order(offset)]
levels_by_pool <- fread(file.path(input,"fifth_samples.tsv.gz"))
fifths <- fread(file.path(input,"scale_fifths.tsv"))
pieces <- fread(file.path(input,"scale_fifths_terms.tsv"))
genes <- readRDS(file.path(input,"scale_genes.rds"))
range_matches <- fread(file.path(input,"scale_overlap.tsv"))
reference <- "ac20"
pools <- c("F1","F2","M1","M2")
marks <- c("T","H","F")
fields <- c(paste0("C_",pools),paste0("M_",pools))

# 38u1.1  Keep all samples in acquisition order before selecting the adults
# Each high and low fifth is defined by a normal reference. At the gene
# scale, use all sampled bins of each gene, including its middle positions.
# At the local scale, retain only the two extremes within the top genes.
level <- levels_by_pool[local==reference & gene_rank==reference & fifth %in% c(1,5)]
stopifnot(!anyDuplicated(level,by=c("fifth","quantity","sample_id")),identical(lookup$offset,0:15),
          setequal(lookup$sample_id,level$sample_id))
adult <- lookup[stage=="adult"]
stopifnot(identical(adult$condition,rep(c("control","mutant"),each=4)),
          identical(adult$batch,rep(1:2,4)),identical(adult$sex,rep(c("female","male"),each=2,times=2)))
adult_levels <- function(rank, measure) {
    x <- level[fifth==rank & quantity==measure]
    stopifnot(nrow(x)==16L,!anyDuplicated(x$sample_id))
    y <- x$mean[match(adult$sample_id,x$sample_id)]
    stopifnot(all(is.finite(y)))
    setNames(y,fields)
}
between <- adult_levels(5,"all_H") - adult_levels(1,"all_H")
within_top <- adult_levels(5,"difference_H")
stopifnot(max(abs(within_top - (adult_levels(5,"high_H") - adult_levels(5,"low_H"))))<1e-10)
gaps <- cbind(data.table(group=c("between","within_top")), as.data.table(rbind(between,within_top)))
gaps[, ctrl:=rowMeans(.SD), .SDcols=fields[1:4]]
gaps[, mut:=rowMeans(.SD), .SDcols=fields[5:8]]
gaps[, delta:=mut-ctrl]
print(gaps)
write_precise(gaps,file.path(out,"contrast_levels.tsv"))

# 38u1.2  How much do the other gene groups contribute? --------------------
# This comparison followed inspection of the overall within-gene result.
# Keep the fifth order and the two batch signs for every gene.
primary <- fifths[gene_rank==reference & local==reference & mass=="equal" & stage=="adult"]
series <- primary[mark=="H" & fifth>0][order(fifth)]
population <- genes[local==reference & mass=="equal"]
population[, top:=ac20_q==5L]
groups <- population[, .(genes=.N, bins=sum(bins), tail_bins=sum(bins %/% 5L),
    positive=sum(H>0), both_pos=sum(H_b1>0 & H_b2>0), gap=mean(H)), by=top]
stopifnot(sum(series$genes)==nrow(population),sum(series$positive)==sum(population$H>0),
          abs(series[fifth==5,mean]-gaps[group=="within_top",delta])<1e-10)
print(groups)
print(series[,.(fifth,genes,mean,pool_lo,pool_hi,positive,both_pos)])
write_precise(series,file.path(out,"contrast_fifths.tsv"))
write_precise(groups,file.path(out,"contrast_groups.tsv"))

# 38u1.3  Follow total modified CG on each side of the local comparison ----
# Compare the four mutant pools with controls sharing sex and batch.
# For this panel uncertainty is the two-sided t interval over those four
# differences. No additional replication is gained by counting CpGs.
pool_effect <- function(mark,side) {
    x <- adult_levels(5,paste(side,mark,sep="_"))
    pairs <- setNames(x[5:8]-x[1:4], pools)
    estimate <- mean(pairs)
    error <- qt(.975,3) * sd(pairs)/2
    cbind(data.table(mark,side,ctrl=mean(x[1:4]),mut=mean(x[5:8]),
        effect=estimate,lo=estimate-error,hi=estimate+error),as.data.table(as.list(pairs)))
}
print(pool_effect("T","low"))
print(pool_effect("T","high"))
effects <- list()
for (mark in marks) for (side in c("low","high")) {
    effects[[paste(mark,side)]] <- pool_effect(mark,side)
}
at_top <- rbindlist(effects)
summary <- dcast(at_top,mark~side,value.var="effect")
summary[, gap:=high-low]
top_fifth <- primary[fifth==5L & mark %in% marks]
summary <- merge(summary,top_fifth[,.(mark,genes,positive,both_pos,mean)],by="mark")
summary <- summary[match(marks,mark)]
stopifnot(nrow(summary)==3L,max(abs(summary$gap-summary$mean))<1e-10)
terms <- pieces[gene_rank==reference & local==reference & mass=="equal" & fifth==5]
stopifnot(nrow(terms)==1L,abs(terms$amount+terms$composition-summary[mark=="H",gap])<1e-10)
print(summary)
print(terms[,.(amount,composition,H_high,H_low)])
write_precise(at_top,file.path(out,"contrast_high.tsv"))
write_precise(summary,file.path(out,"contrast_table.tsv"))
write_precise(terms,file.path(out,"contrast_terms.tsv"))

# 38u1.4  Are there enough comparable genes at the same activity levels? ---
# Both local extremes matter. A top gene and a lower-ranked gene share
# support only when both of their levels land in the same respective bins.
matched <- range_matches[local==reference & gene_rank==reference & comparator=="remaining" &
        mark=="H" & which=="top_minus_other",.(width,match,top_n,other_n,mass,top_neff,other_neff,
        adult,adult_lo,adult_hi)]
print(matched)
write_precise(matched,file.path(out,"contrast_support.tsv"))
cat("Saved two-scale comparisons and support diagnostics in",out,"\n")
