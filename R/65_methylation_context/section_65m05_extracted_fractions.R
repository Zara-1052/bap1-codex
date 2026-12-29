# 65_methylation_context/section_65m05_extracted_fractions.R
# Are the pool-level results similar in the earlier, rounded laboratory extracts?
# Unit    One unique tested autosomal BED interval per context and modification.
# Inputs  65m01 paired BEDs, laboratory Extract regional fractions and sample order.
# Outputs 65_methylation_context/tables/extract_{inputs,fits}.rds,
#         extract_{genotype,sex,alignment}.tsv and extract_tests.tsv.gz.
# From research/R in mariner_env run   Rscript 65_methylation_context/section_65m05_extracted_fractions.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/extract_models.R")
meta <- read_meta()
tested <- readRDS(file.path(tables,"tested.rds"))

# 1. Align an island by both BED edges before asking about genotype.
# The column order here follows the laboratory extract. Interleaving
# genotypes without changing the model would test a different contrast.
example <- align_extract("cgi","mc",tested$cgi,meta)
print(head(example$rows))
print(example$meta)
print(example$y[1:3,])
print(head(example$rows[!example$rows$complete,]))
print(pool_contrasts(example$meta))

# 2. Keep incomplete rows available for inspection before fitting.
# First occurrences remove repeated shore and shelf intervals from
# this independent estimate. Section 65m03 retains those duplicates.
inputs <- list()
alignment <- list()
for (ctx in contexts) for (mark in marks) {
  name <- paste(ctx,mark,sep="_")
  d <- align_extract(ctx,mark,tested[[ctx]],meta)
  inputs[[name]] <- d
  alignment[[name]] <- data.frame(context=ctx,mark,tested=sum(tested[[ctx]]$Chromosome %in% autosomes),
      unique_tested=nrow(d$rows),duplicate_extract=length(d$duplicate_extract),
      absent=sum(is.na(d$rows$extract_row)),incomplete=sum(!d$rows$complete))
}
print(bind_rows(alignment))
saveRDS(inputs,file.path(tables,"extract_inputs.rds"))
write_precise(bind_rows(alignment),file.path(tables,"extract_alignment.tsv"))

# 3. Keep variance above 1e-12 on the angular scale. This is the
# amended verification rule. Reserve an uninformative p=1 for a
# constant feature when computing BH across the complete family.
results <- extract_review(inputs,screen="variance")
print(results$genotype)
saveRDS(results$fits,file.path(tables,"extract_fits.rds"))
write_precise(results$genotype,file.path(tables,"extract_genotype.tsv"))
write_precise(results$sex,file.path(tables,"extract_sex.tsv"))
write_precise(results$rows,file.path(tables,"extract_tests.tsv.gz"))
cat("Saved",length(results$fits),"models of extracted regional fractions in",tables,"\n")
