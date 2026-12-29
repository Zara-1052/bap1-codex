# 05_support/historical/section_05h_ledger_keys.R
# Why did the first comparison of the direct queries and coverage ledger fail?
# Unit: targeted locus by library. Inputs: 05a and 05b saved tables.
# Outputs: 05_support/historical/{unmatched_first,corrected_queries,join_counts}.tsv
# Working directory: research/R
# Rscript 05_support/historical/section_05h_ledger_keys.R

suppressPackageStartupMessages(library(dplyr))
tables <- "05_support/tables"
out <- "05_support/historical"
focus <- read.delim(file.path(tables, "focus.tsv"))
counts <- data.table::fread(file.path(tables, "per_library.tsv.gz"), data.table = FALSE,
                            na.strings = "NA", check.names = FALSE)
tabix <- read.delim(file.path(tables, "tabix.tsv"))
full <- readRDS(file.path(tables, "intervals.rds"))
ids <- readRDS("01_measurements/tables/library_qc.rds")$sample_id

# 1. Historical failure. A gene label was required even on patch spans and
# flanks stored only by contig. This loses requests before checking depth.
original_key <- c("section", "chrom", "start", "end", "name")
first <- focus %>% filter(section != "upstream_peak") %>% select(all_of(original_key), key)
joined <- inner_join(first, counts, by = original_key, relationship = "many-to-one")
unmatched <- anti_join(first, counts, by = original_key)
print(count(unmatched, section))
stopifnot(nrow(unmatched) > 0L)
data.table::fwrite(unmatched, file.path(out, "unmatched_first.tsv"), sep = "\t")

# 2. Use the full feature ledger for genes and peaks. Check individual
# libraries only for regions that have a row in the detailed ledger.
key_fields <- c("section", "chrom", "start", "end")
mapped <- focus %>% mutate(section = recode(section, patch = "fix", left = "left50000",
                                              right = "right50000", upstream_peak = "ub"))
features <- mapped %>% filter(section %in% c("gene", "ub")) %>%
  left_join(select(full, all_of(key_fields), fix_n, P12_calls, adult_calls, nref),
            by = key_fields, suffix = c("", "_ledger"), relationship = "one-to-one")
stopifnot(all(features$P12_calls == features$P12_calls_ledger),
          all(features$adult_calls == features$adult_calls_ledger),
          all(features$nref == features$nref_ledger))
keys <- features$key[features$section == "gene" & features$fix_n > 0]
request <- mapped %>% filter(key %in% keys | !section %in% c("gene", "ub")) %>%
  select(all_of(key_fields), key)
corrected <- request %>% left_join(counts, by = key_fields, relationship = "many-to-one") %>%
  select(key, all_of(ids)) %>% tidyr::pivot_longer(-key, names_to = "sample_id", values_to = "packed") %>%
  left_join(tabix, by = c("key", "sample_id"), relationship = "one-to-one")
stopifnot(nrow(corrected) == length(ids) * nrow(request), all(corrected$calls == corrected$packed))
summary <- data.frame(branch = c("historical", "corrected features", "corrected detailed queries"),
                      asked = c(nrow(first), nrow(features), nrow(request)),
                      recovered = c(nrow(joined), sum(!is.na(features$nref_ledger)),
                                    n_distinct(corrected$key)))
print(summary)
data.table::fwrite(corrected, file.path(out, "corrected_queries.tsv"), sep = "\t")
data.table::fwrite(summary, file.path(out, "join_counts.tsv"), sep = "\t")
cat("Saved unmatched requests and independently checked calls in", out, "\n")
