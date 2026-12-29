# 61_state_mixture/section_61e_atac_effects.R
# Do adult mutant libraries shift toward sites with matched DNA and histone changes?
# Unit: a within-library log2 ratio of mean counts in two disjoint sets of atlas elements.
# Inputs: 61b ATAC counts, 61d groups, 61a coordinates and bulk key.
# Outputs: 61_state_mixture/tables/{libraries,effects,contrasts}.tsv.gz, genotype_assignments.tsv.
# Working directory: research/R
# Rscript 61_state_mixture/section_61e_atac_effects.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
panels <- readRDS(file.path(out,"panels.rds"))
bulk <- read.delim(file.path(out,"bulk.tsv"))
pairs <- contrast_pairs(panels)
data.table::setDTthreads(1L)
stopifnot(all(panels$panel_id==seq_len(nrow(panels))-1L),identical(bulk_names,bulk$name))
write_precise(data.frame(assignment=seq_len(nrow(assignments)),observed=seq_len(nrow(assignments))==
               observed_assignment,assignments>0),file.path(out,"genotype_assignments.tsv"))

# 1. Start with tiles normally gaining modified CG. The numerator passes both
# mark increases. The denominator passes neither. Normalize by the number of
# elements so a larger group does not automatically have a larger signal.
example <- subset(pairs,mode=="main" & split=="11" & name=="G_both__G_neither")
first <- panels$ordered_ids[[example$a+1L]]+1L
second <- panels$ordered_ids[[example$b+1L]]+1L
insertions <- bulk_counts()
by_animal <- data.frame(bulk[c("name","sample","gt","collection")],
      both=colMeans(insertions[first,]),neither=colMeans(insertions[second,]))
by_animal$log2_ratio <- log2(by_animal$both/by_animal$neither)
print(by_animal)
fit <- lm(log2_ratio~collection+gt,by_animal)
print(summary(fit)$coefficients)
print(library_effect(by_animal$log2_ratio))
write_precise(by_animal,file.path(out,"both_neither_example.tsv"))

# 2. The common distant-site denominator cancels when taking a ratio between
# two groups. It is needed to show the individual group directions.
selector <- panel_selector(panels,nrow(elements))
a <- pairs$a+1L
b <- pairs$b+1L
analyze_assay <- function(assay) {
  counts <- bulk_counts(assay)
  totals <- as.matrix(selector%*%counts)
  stopifnot(min(totals)>0)
  scale <- panel_scaling(panels,totals)
  log_signal <- log2(scale$relative)
  values <- library_effect(log_signal)
  difference <- library_effect(log_signal[a,]-log_signal[b,])
  stopifnot(max(abs(values$effect[a]-values$effect[b]-difference$effect))<1e-12)

  # Remove counts on one chromosome at a time while fixing marker identities.
  # The normalizing factors for group sizes are genotype-invariant and cancel.
  skip <- vapply(autosomes,function(chr) {
    absent <- which(elements$chrom==chr)
    adjusted <- totals-as.matrix(selector[,absent]%*%counts[absent,])
    stopifnot(all(adjusted>0L))
    normalized <- panel_scaling(panels,adjusted)$relative
    library_effect(log2(normalized),exact=FALSE)$effect
  },numeric(nrow(panels)))
  genomic <- chromosome_interval(values$effect,skip)
  genomic_delta <- chromosome_interval(difference$effect,skip[a,]-skip[b,])
  metadata <- panels[setdiff(names(panels),"ordered_ids")]
  list(libraries=data.frame(panels[c("panel_id","number")],assay=assay,denom=scale$denom,totals),
       effects=data.frame(metadata,assay=assay,min_counts=apply(totals,1,min),
         ctrl_relative=2^values$ctrl_mean,mut_relative=2^values$mut_mean,values,genomic),
       contrasts=data.frame(pairs,assay=assay,difference,genomic_delta))
}

# 3. Variation across fragment rules probes measurement sensitivity on the
# same animals. For each rule, compare to all 400 balanced assignments.
analysis <- setNames(lapply(assays,analyze_assay),assays)
for (table in c("libraries","effects","contrasts")) {
  rows <- do.call(rbind,lapply(analysis,"[[",table))
  write_precise(rows,file.path(out,paste0(table,".tsv.gz")))
}
primary <- subset(analysis$end$contrasts,mode=="main" & split=="11")
print(primary[c("name","n1","n2","march","july","effect","lo","hi","permutations")])
stopifnot(abs(primary$effect[primary$name==example$name]-coef(fit)["gtmut"])<1e-12)
cat(nrow(pairs),"comparisons per assay saved to",out,"\n")
