# 29_coding/section_29c14b_split_ranks.R
# Can the logarithm implementation break ties between otherwise identical split count ratios?
# Unit    One eligible coding gene, one mark and one control half.
# Inputs  29c14 full-depth relative changes and unrounded R log profiles, 29c12 counts.
# Outputs 29_coding/tables/ split_rank_changes.tsv and coding_model_inputs.rds for 29c21.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c14b_split_ranks.R

library(data.table)
setDTthreads(1L)
source("29_coding/block_measurements.R")
out <- study_tables
d <- fread(file.path(out,"coding_methyl_forms.tsv.gz"),na.strings="NA")
signals <- readRDS(file.path(out,"coding_split_signals.rds"))
stopifnot(identical(d$id,signals$id))
records <- list()

# 29c14b.1  Repeat the history's elementary logarithm ----
# A difference of two logs can change by a final binary digit,
# enough to split a collection of ties in Spearman correlations.
# Use the same counts and full autosomal depth for both methods.
# The source computed these rank comparisons before exporting the TSV.
for (mark in c("me1","adult","early")) {
  path <- file.path(out,paste0("coding_",mark,"_"))
  s <- fread(paste0(path,"libraries.tsv"))
  counts <- fread(paste0(path,"counts.tsv.gz"))[scope=="coding" & mode=="map30"]
  raw <- as.matrix(counts[match(d$id,id),s$key,with=FALSE])
  original <- historical_log(sweep((raw+.5)*1e6,2L,s$map30,"/"))
  native <- signals$profiles[[mark]]
  stopifnot(max(abs(original-native))<1e-12)
  for (half in names(halves)) {
    take <- halves[[half]]
    first <- group_change(native[,take])
    second <- group_change(original[,take])
    field <- paste0(mark,"_delta_",half)
    old_rank <- rank(first)
    rank_now <- rank(second)
    shifted <- which(old_rank!=rank_now)
    records[[field]] <- data.table(id=d$id[shifted],term=field,log2_R=first[shifted],
                                  log2_original=second[shifted],rank_R=old_rank[shifted],
                                  rank_original=rank_now[shifted])
    d[,(field):=second]
  }
}
changed <- rbindlist(records)
print(changed[,.(genes=.N,max_abs=max(abs(log2_R-log2_original)),max_rank=max(abs(rank_R-rank_original))),by=term])
write_precise(changed,file.path(out,"split_rank_changes.tsv"))
saveRDS(d,file.path(out,"coding_model_inputs.rds"))
cat("Saved the split-specific inputs before decimal serialization in",out,"\n")
