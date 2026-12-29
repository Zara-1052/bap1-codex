# 31_panels/historical/section_31o5_label_repairs.R
# How do an overflow and a merged background affect the July claims?
# Unit is one historical peak or domain enrichment contrast.
# Inputs are 31o4, the 31b mask and whole domains, and July compartments.
# Outputs under 31_panels/historical/reconstructed include arithmetic.tsv,
# overflow.tsv, domain_backgrounds.tsv and background_changes.tsv.
# Working directory is research/R
# Rscript 31_panels/historical/section_31o5_label_repairs.R

source("31_panels/panel_intervals.R")
source("31_panels/overlap_measures.R")
source("shared/precision.R")
out <- "31_panels/historical/reconstructed"
base <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"workdir/overlap/runs",
                  "260720_Fig1_HM_in_structure/beds")
old <- fread(file.path(out,"july_tests.tsv"),na.strings="NA")
domains <- fread(file.path(out,"domains.tsv.gz"))
regions <- readRDS("31_panels/tables/panel_regions.rds")
compartment <- c("A_cmpt","B_cmpt","PC1_up","PC1_down")
tad <- c("TAD_up","TAD_down","TAD_invariant")
seed <- 42L
n_draw <- 1000000L

# 1. Widen the multiply before division. n and K individually fit in an
# integer, but their product can exceed 2,147,483,647. Every observed
# overlap, simulated draw and adjusted probability remains fixed.
derived <- copy(old)
derived[,product:=as.numeric(n_query)*n_target_in_universe]
derived[,overflow:=product>.Machine$integer.max]
derived[,correct_expected:=product/n_universe]
derived[,correct_log2FE:=pmax(-10,pmin(10,log2(observed/correct_expected)))]
derived[,correct_direction:=ifelse(observed>=correct_expected,"enriched","depleted")]
stopifnot(identical(derived$overflow,is.na(derived$expected)))
print(derived[overflow==TRUE,.(QuerySet,TargetSet,observed,product,
        correct_expected,correct_log2FE,correct_direction,padj)])
write_precise(derived,file.path(out,"arithmetic.tsv"))
write_precise(derived[overflow==TRUE],file.path(out,"overflow.tsv"))

# 2. TAD queries were whole domains, but the background had been merged.
# In an exchangeable-label comparison every query must be a subset
# of the background on the same coordinate key. The earlier total of
# 2,846 regions is smaller than even the 2,861 invariant domains.
# The null draw was capped while the observed overlap remained uncapped.
targets <- setNames(lapply(compartment,function(label) {
    unmasked(read_autosomes(file.path(base,paste0(label,".bed"))),regions$mask)
}),compartment)
earlier <- old[group=="Fig1_TAD_in_cmpt"]
print(earlier[capped==TRUE,.(TargetSet,other_hits,other_misses,z,padj)])
original_merged <- unmasked(fread(file.path(out,"merged.tsv")),regions$mask)
inferred <- domains[used==TRUE,.(chrom,start,end,label=paste0("TAD_",category))]
whole <- regions$tads[,.(chrom,start,end,
            label=fcase(up,"TAD_up",down,"TAD_down",default="TAD_invariant"))]
identity <- copy(inferred)
identity[,in_merged:=same_interval(inferred,original_merged)]
identity[,in_whole:=same_interval(inferred,whole)]
print(identity[, .N,by=.(label,in_merged,in_whole)])
write_precise(identity,file.path(out,"domain_keys.tsv.gz"))

# 3. Separate the denominator repair from replacing the population.
# First keep the inferred earlier domain labels and restore each distinct
# interval as a background observation. Then run the later December
# population with all whole domains and the same four compartment targets.
family <- function(data) {
    queries <- setNames(lapply(tad,function(name) data[label==name, ..bed_key]),tad)
    universe <- data[, ..bed_key]
    stopifnot(!anyDuplicated(universe),sum(vapply(queries,nrow,integer(1)))==nrow(universe))
    test_label_family(queries,targets,universe,seed=seed,draws=n_draw)
}
unmerged <- family(inferred)
published <- family(whole)
columns <- setdiff(names(unmerged),c("exact_p","exact_adj"))
combined <- rbindlist(list(merged=earlier[,..columns],
    unmerged=unmerged[,..columns],whole=published[,..columns]),idcol="version")
write_precise(combined,file.path(out,"domain_backgrounds.tsv"))
changes <- dcast(combined,QuerySet+TargetSet~version,
     value.var=c("n_universe","observed","log2OR","padj","direction"))
changes[,decision_from_merge:=(padj_merged<.05)!=(padj_unmerged<.05)]
changes[,decision_from_new_population:=(padj_unmerged<.05)!=(padj_whole<.05)]
changes[,direction_from_merge:=direction_merged!=direction_unmerged]
changes[,direction_from_new_population:=direction_unmerged!=direction_whole]
print(changes[QuerySet=="TAD_invariant",.(TargetSet,padj_merged,padj_unmerged,padj_whole,
                 log2OR_merged,log2OR_unmerged,log2OR_whole)])
print(changes[,.(decision_repairs=sum(decision_from_merge),decision_population=sum(decision_from_new_population),
                  direction_repairs=sum(direction_from_merge),direction_population=sum(direction_from_new_population))])
write_precise(changes,file.path(out,"background_changes.tsv"))
cat("Saved the two repairs and distinct population change in",out,"\n")
