# 97_meeting/section_97mt08_pool_and_endpoint_decisions.R
# Which decisions change the early list, and what does one restored base change?
# Unit: one assay interval, identified by its original index plus the measured
# coordinates. Compare a fixed model family before changing the coordinates.
# Inputs: 06a P12 release, 07b/c endpoints, 08a and 08c models,
# 09a/c corrected calls and equivalence, 03 coding intervals.
# Outputs: tables/{pool_calls,pool_decisions,peak_edges,gene_spans,reciprocal,
# adult_changed_peaks}.tsv and P12_decisions.tsv.gz.
# Working directory: research/R
# Rscript 97_meeting/section_97mt08_pool_and_endpoint_decisions.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_meeting/tables"
historical <- "08_pool_models/historical"
count_dir <- "07_regional_counts/tables"
effects <- "09_endpoint_effects/tables"
alpha <- .05
gene_release <- read.delim("06_reported_regions/historical/P12_genes.tsv.gz")
fit <- read.delim(file.path(historical,"P12_genes_exact_models.tsv.gz"))
design <- readRDS("08_pool_models/tables/designs.rds")
print(design$P12$genotype)
print(design$adult$genotype)

# 1. The "original binomial test" in HTML 32 takes the original p
# values but repeats BH after excluding other chromosomes. Count both.
# P12 has partial coverage. Use the source row number before any filter.
reported <- gene_release %>% mutate(source_idx=row_number()-1L) %>%
    filter(autosome) %>%
    transmute(source_idx,chrom,start,end,name,mc_delta,mc_p,mc_q,
              released=mc_q<alpha,auto_q=p.adjust(mc_p,"BH"),binomial=auto_q<alpha)
paired <- fit %>% filter(method=="edgeR",mark=="mc") %>%
    transmute(source_idx,estimate,q,called=q<alpha,loss=called & estimate<0)
decisions <- left_join(reported,paired,by="source_idx",relationship="one-to-one")
stopifnot(nrow(decisions)==nrow(paired),!anyNA(decisions$called))
changed <- decisions %>% filter(released!=binomial)
print(head(select(changed,name,chrom,start,end,mc_q,auto_q,q)))
print(count(decisions,released,binomial,called))
write_precise(decisions,file.path(out,"P12_decisions.tsv.gz"))
write_precise(changed,file.path(out,"pool_decisions.tsv"))

# Compare list sizes and their intersections. The proportional drop
# refers to the total list size, not the fraction of IDs lost.
summary <- decisions %>% summarise(genes=n(),released=sum(released),
    autosomal=sum(binomial),edgeR=sum(called),edgeR_loss=sum(loss),
    retained=sum(binomial & called),paired_only=sum(!binomial & called),
    drop=1-edgeR/autosomal,drop_from_release=1-edgeR/released,
    pools=sum(design$P12$genotype[,"gt"]==1))
print(summary)
write_precise(summary,file.path(out,"pool_calls.tsv"))

# 2. For the P12 summits the omitted base is on the left. The interval
# width is the BED end minus the BED start. Distinguish every recovered
# measurement from newly discovered genotype effects.
summits <- readRDS(file.path(count_dir,"P12_peaks.rds"))
stopifnot(all(summits$zero_based_start==summits$start-1L))
edges <- summits %>% group_by(Annotation) %>%
    summarise(width=unique(exclusive_end-zero_based_start),before=sum(archived),
        after=sum(eligible),extra=sum(eligible & !archived),.groups="drop")
print(edges)
print(head(select(filter(summits,eligible & !archived),chrom,zero_based_start,
                  exclusive_end,Annotation,min_depth_corrected)))
write_precise(edges,file.path(out,"peak_edges.tsv"))

# 3. Adult peaks use full widths. Of those measured under both
# coordinate definitions, which gain peak lost a supported increase?
adult <- read.delim(file.path(effects,"adult_peaks_effects.tsv.gz"))
changes <- adult %>% filter(archived,Annotation=="K119ub_Up",original_call!=call) %>%
    select(row_id,chrom,zero_based_start,exclusive_end,mark,original_call,call,
           original_pp,effect,original_q,q)
print(changes)
write_precise(changes,file.path(out,"adult_changed_peaks.tsv"))

# 4. The gene error was on the right. Match versioned identifiers and
# both corrected endpoints to the coding gene annotation. Show failures
# before dropping genes that were not measured in all eight adult pools.
intervals <- readRDS(file.path(count_dir,"adult_genes_keys.rds"))
coding <- read.delim("03_regions/tables/genes.tsv.gz")
joined <- intervals %>% transmute(chrom,start=zero_based_start,end=end+1L,gene_id,name,
    archived,proper_end=end==exclusive_end) %>%
    left_join(select(coding,chrom,start,end,gene_id,name,gene_type),
        by=c("chrom","start","end","gene_id","name"),relationship="one-to-one")
unmatched <- filter(joined,!proper_end | is.na(gene_type))
if(nrow(unmatched)) {print(head(unmatched));stop("Review coding spans")}
spans <- count(joined,archived,gene_type)
print(spans)
write_precise(spans,file.path(out,"gene_spans.tsv"))

# 5. Count reciprocal changes and one-point equivalence separately.
# inside_1 is the BH-adjusted maximum of the two one-sided p values
# calculated in 09c across all eligible genes, before conditioning.
gene_test <- read.delim(file.path(effects,"gene_equivalence.tsv.gz"))
joint <- gene_test %>% filter(mc_call==1,hmc_call== -1)
stopifnot(nrow(joint)==sum(gene_test$new_joint),all(joint$new_joint))
print(filter(gene_test,new_joint!=original_joint) %>% select(name,original_joint,new_joint))
repeated <- joint %>% summarise(genes=n(),within=sum(abs(delta)<1),
    equivalent=sum(inside_1<alpha),genome_tested=nrow(gene_test))
print(repeated)
write_precise(repeated,file.path(out,"reciprocal.tsv"))
cat("Saved the family, coordinate and equivalence decisions in",out,"\n")
