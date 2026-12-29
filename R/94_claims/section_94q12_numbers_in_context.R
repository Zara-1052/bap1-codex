# 94_claims/section_94q12_numbers_in_context.R
# Which claims disagree with their original measurements at the precision quoted?
# Unit    A stated result, sometimes combining several numerical components
# Inputs  94q07–11 estimates under the historical definitions and named revisions
# Outputs 94_claims/tables/numbers/ with all components, decisions, changed values and exceptions
# From research/R run   Rscript 94_claims/section_94q12_numbers_in_context.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/numbers"
files <- c("94q07" = "laboratory.tsv", "94q08" = "activity.tsv", "94q09" = "polycomb.tsv",
           "94q10" = "references.tsv", "94q11" = "regional.tsv")
read_numbers <- function(file) read.delim(file.path(out, file), stringsAsFactors = FALSE)
measurements <- bind_rows(lapply(files, read_numbers), .id = "section")
stopifnot(!anyDuplicated(measurements[c("id", "component")]))
# The exact labels come from the first report. Here the R column
# "then" is the independently reconstructed review estimate. "updated"
# changes the named rule. It need not target the same estimand.

# 94q12.1  Apply the number of decimals used in the statement
# The review used a half-unit tolerance after rounding at the stated
# precision. One count is reported to the nearest ten, so digits is −1.
example <- filter(measurements, id == "diffbind_lab") %>%
  mutate(printed = round(then, digits), agreed = printed == stated)
print(example[c("id", "label", "stated", "then", "printed", "agreed")])
components <- measurements %>% mutate(
  printed = round(then, digits), new_print = round(updated, digits),
  matched = abs(printed - stated) < 10^(-digits) / 2 + 1e-12,
  revision = updated - then, visible_change = printed != new_print,
  sign_change = sign(then) != sign(updated))
stopifnot(all(is.na(components$stated) == !is.na(components$wording)))

# 94q12.2  Require every component to agree
# Statements concerning a range, selected classes or the geographic
# extent of a shift have explicit tests in the originating section.
decisions <- components %>% group_by(section, id) %>% summarise(
  components = n(), mismatched_numbers = sum(!matched, na.rm = TRUE),
  status = if (any(!is.na(wording))) first(wording) else if (all(matched)) "MATCH" else "MISMATCH",
  revised_print = any(visible_change), sign_switch = any(sign_change), .groups = "drop")
disagreements <- filter(decisions, status != "MATCH")
print(count(decisions, status))
print(disagreements)
print(filter(components, sign_change))
write_precise(components, file.path(out, "comparison.tsv"))
write_precise(decisions, file.path(out, "decisions.tsv"))
write_precise(disagreements, file.path(out, "exceptions.tsv"))
write_precise(filter(components, visible_change), file.path(out, "visible_revisions.tsv"))
cat("Saved", nrow(components), "components in", nrow(decisions), "reported groups to", out, "\n")
