# 39_contact_reviews/section_39o2_contact_units.R
# What does contact preference add beyond gene membership and mean PC1?
# Units  one focal gene, one Hi-C library and one projected Polycomb pair
# Inputs  38v2 exact rank intervals, 38p4 models, 39i1 library measurements,
#         39j1 projected loops, 39j3 short contrasts, 39k1 PC1 means
# Outputs  tables/synthesis/{four_groups,control_models,brief_contacts,
#          all_ranges,preference_changes,ordinary_comparison,pc1_change,
#          loop_denominators,short_effects}.tsv
# Working directory  research/R
# Rscript 39_contact_reviews/section_39o2_contact_units.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
input <- "39_contact_reviews/tables"
out <- file.path(input,"synthesis")
dir.create(out,showWarnings=FALSE)
genes <- "38_gene_contacts/tables"
partner <- fread(file.path(genes,"synthesis/mutant_ranks.tsv"))
model <- fread(file.path(genes,"reference_comparisons.tsv"))
library_data <- fread(file.path(input,"by_library.tsv"))
marks <- fread(file.path(input,"marks_by_library.tsv"))
cases <- c("long","trans")
ages <- c("P13","adult")

# 39o2.1  Define the stringent twelve-library comparison --------------------
# Each of four group means must favor the other gene by more than 1.5-fold.
# Each DNA contrast averages the two ways of assigning separate batches to
# the center and its partners. The F−T interval uses paired omissions.
ranked <- partner[condition=="other_1.5"]
stopifnot(nrow(ranked)==3L, abs(ranked[target=="F-T",rho_gap]-
          (ranked[target=="F",rho_gap]-ranked[target=="T",rho_gap]))<1e-10)
ranked[, percent_closer := 100*closer]
print(ranked)
write_precise(ranked,file.path(out,"four_groups.tsv"))

# The adjustment comparison uses control P13 Hi-C alone and requires
# measured reference signals. Its 592 focal genes are a different group.
adjusted <- model[group=="P13_other15" & target %in% c("F","T","F-T") &
        stat=="rho_gap" & model %in% c("raw","P12","granule","acetyl","external")]
print(adjusted[target=="F-T",.(model,rows,genes,value,lo,hi)])
write_precise(adjusted,file.path(out,"control_models.tsv"))

# 39o2.2  Use a separate denominator at each genomic range -----------------
# The 430 windows were selected on adult control H3K27me3. Conditional
# expected contact counts incorporate the range-specific totals for the
# two endpoints. The geometric mean of the observed/expected ratios
# defines the value of a genotype group.
measured <- library_data[scheme=="balanced" & omit=="none" & panel=="hub"]
stopifnot(all(measured$all_bins==430L),uniqueN(measured$sample)==12L,nrow(measured)==48L,
    !anyDuplicated(measured,by=c("sample","band")))
measured[,ratio:=observed/conditional]
stopifnot(all(is.finite(measured$ratio)),max(abs(log2(measured$ratio)-measured$preference))<1e-12)
print(measured[sample=="adult_ctrl_M1",.(band,n_pairs,observed,conditional,ratio)])
write_precise(measured,file.path(out,"all_ranges.tsv"))

# Reassign three of six animal labels within an age. Exact two-sided
# probabilities cannot be smaller than 2 / 20. The separate Welch
# limits describe variation among libraries under the fitted model.
effects <- function(score,genotype) {
    ctrl <- score[genotype=="ctrl"]
    mut <- score[genotype=="mut"]
    stopifnot(length(ctrl)==3L,length(mut)==3L)
    test <- t.test(mut,ctrl,var.equal=FALSE)
    d <- mean(mut)-mean(ctrl)
    alternatives <- combn(1:6,3,function(i) mean(score[i])-mean(score[-i]))
    pct <- function(v) 100*(2^v-1)
    list(control=2^mean(ctrl),mutant=2^mean(mut),pct=pct(d),
         pct_lo=pct(test$conf.int[1]),pct_hi=pct(test$conf.int[2]),
         two_sided_fraction=mean(abs(alternatives)>=abs(d)-1e-12),
         completely_separated=max(mut)<min(ctrl))
}
summaries <- measured[,effects(log2(ratio),genotype),by=.(band,comparison=age)]
print(summaries)
write_precise(summaries,file.path(out,"preference_changes.tsv"))
dots <- measured[band %in% cases]
dots[, line := (match(band,cases)-1L)*2L + match(age,ages)]
setorder(dots,line,genotype,sample)
stopifnot(all(summaries[band %in% cases,completely_separated]),nrow(dots)==24L)
write_precise(dots,file.path(out,"brief_contacts.tsv"))

# 39o2.3  Compare the two site sets within exactly the same samples --------
# A similar shift in average PC1 could still accompany a different change
# in contact preference. Use the paired log ratio before comparing adults.
pc <- marks[stage=="adult" & reference=="adult" & assay=="pc1" & mask=="complete"]
stopifnot(all(pc$n_top==430L),all(pc$n_other==8179L),!anyDuplicated(pc$track))
direction <- function(x) mean(x[pc$condition=="mut"])-mean(x[pc$condition=="ctrl"])
pc1 <- data.table(quantity=c("top","other","value"),delta=c(direction(pc$top),direction(pc$other),direction(pc$value)))
print(pc1)
ordinary <- library_data[scheme=="balanced" & omit=="none" & panel=="ordinary" &
                         age=="adult" & band=="trans"]
strong <- measured[age=="adult" & band=="trans"]
index <- match(strong$sample,ordinary$sample)
stopifnot(length(index)==6L,!anyNA(index),!anyDuplicated(index),all(ordinary$all_bins==8179L),
          all(ordinary$genotype[index]==strong$genotype))
relative <- log2(strong$ratio) - log2(ordinary$observed[index]/ordinary$conditional[index])
paired <- as.data.table(effects(relative,strong$genotype))
print(paired)
write_precise(pc1,file.path(out,"pc1_change.tsv"))
write_precise(paired,file.path(out,"ordinary_comparison.tsv"))

# 39o2.4  Which denominator answers the short-loop question? ---------------
# In one direction start from strengthened loops. In the other start
# from eligible pairs linking two strong sites. Record the actual ID on
# each side of the intersection. Repeat for the corrected BED boundaries.
versions <- c(lab=input,bed=file.path(input,"loop_bed"))
counts <- short <- shared <- list()
for (version in names(versions)) {
    d <- fread(file.path(versions[[version]],"adult_pc_loops.tsv.gz"))
    eligible <- d[eligible_bases==TRUE]
    both <- eligible$left_hub & eligible$right_hub
    gain <- eligible$direction=="up_in_mutant"
    counts[[version]] <- data.table(version,eligible=nrow(eligible),
        gained=sum(gain),both=sum(both),both_gained=sum(both & gain),
        short_gains=sum(both & gain & eligible$short),
        strong_fraction=sum(both & gain)/sum(gain),gain_fraction=sum(both & gain)/sum(both))
    shared[[version]] <- eligible[both,.(version,loop_id,chrom,start1,end1,start2,end2,direction,short)]
    earlier <- fread(file.path(versions[[version]],"short_loops.tsv"))
    short[[version]] <- earlier[panel=="both_PC" & selection=="P13" & comparison=="adult" &
        scheme=="balanced",.(version,metric,pct,pct_lo,pct_hi,delta_log2)]
}
n <- rbindlist(counts)
print(n)
print(rbindlist(short))
write_precise(n,file.path(out,"loop_denominators.tsv"))
write_precise(rbindlist(shared),file.path(out,"strong_pair_ids.tsv"))
write_precise(rbindlist(short),file.path(out,"short_effects.tsv"))
cat("Saved the distinct units of the contact comparisons in",out,"\n")
