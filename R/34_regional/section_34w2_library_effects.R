# 34_regional/section_34w2_library_effects.R
# Do the 25 kb interactions appear across individual DNA and GST libraries?
# Unit  one biological library measured in fixed genomic groups
# Inputs  34d profiles, 34v1 measurements, 34v2 and 34w1 group assignments
# Outputs  34_regional/tables/k36_grid_{models,samples}.tsv,
#          k36_three_library.tsv and k36_three_samples.tsv.gz
# Working directory  research/R. Rscript 34_regional/section_34w2_library_effects.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/context_libraries.R")
out <- "34_regional/tables"
d <- raw_context(out)
profiles <- readRDS(file.path(out,"multi25.rds"))[clean == TRUE]
metadata <- fread(file.path(out,"multi25_metadata.tsv"),colClasses = c(batch = "character"))
choices <- readRDS(file.path(out,"k36_groups.rds"))[c("pooled","control")]
three <- fread(file.path(out,"k36_three_groups.tsv.gz"))

# 34w2.1  Start with the classified sum in all eight adult pools ---------
# The two chromatin measurements determine both group labels. Calculate
# both high-minus-low differences and compare them across genotypes
# at fixed sex and batch. Bins supply measurements, not independent mice.
samples <- metadata[stage == "adult" & mark == "total"]
observed <- context_assay(profiles,profiles$ncg >= 10L,samples)
example <- corner_libraries(observed,samples,choices$pooled)
print(example$samples)
print(example$fit)

# 34w2.2  Test the two ages and the adult PC1 fifths separately -----------
# Rank each GST library over all clean positions before the ten-CpG
# requirement, the same population used for the per-bin response.
results <- context_tests(d,profiles,metadata,choices,three,ranking = "clean")
print(results$k36_grid_models[spec == "pooled"])
print(results$k36_three_library[k == 5L & u == 5L & p == "5_minus_1"])
for (name in names(results)) {
    suffix <- if (name == "k36_three_samples") ".tsv.gz" else ".tsv"
    write_precise(results[[name]],file.path(out,paste0(name,suffix)))
}
cat("Saved age-specific interactions and adult PC1 estimates in",out,"\n")
