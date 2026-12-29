# Rscript verification/contacts/check_93b2.R
# Restore the first release's fixed five decimals exactly. Maxima below
# use the unrounded estimate and a bound of half a final decimal unit.
# The unrounded all-autosome check allows 1e-10 points for matrix reduction
# and t quantile differences. Numerical comparisons never replace key checks.
source("verification/contacts/compare.R")
source("shared/formats.R")
v <- "verification/contacts"
source <- "../reviews/opus_audit/astra_unreviewed"
read_new <- function(f) fread(file.path("93_rechecks/tables/four", f))
checks <- list()
x <- read_new("estimates.tsv")
y <- read_new("contrasts_by_pool.tsv.gz")[drop == "full"]
library <- fread("../investigations/acquisition/results/libraries.tsv")
pools <- read_new("pools.tsv")
for (type in c("control", "mutant")) {
  pool <- pools[[paste0("sample_id_", type)]]
  prior <- library[match(pool, sample_id)]
  stopifnot(prior$stage == pools$stage, prior$sex == pools$sex, prior$condition == type,
            prior$offset == pools[[paste0("offset_", type)]])
}
pairs <- dcast(y, scope + scheme + age + form + contrast ~ pair, value.var = "value")
wide <- merge(x, pairs, by = c("scope", "scheme", "age", "form", "contrast"), all = TRUE)
first <- wide[scope != "recounted"]
old <- fread(file.path(source, "results/four_dna_L1.tsv"))
keys <- c("scope", "n", "scheme", "age", "form", "contrast")
checks$L1 <- check_columns(first, old, "regional unrounded versus printed", keys,
                            tolerance = 5e-6)
printed <- copy(first)
for (col in setdiff(names(old), keys)) set(printed, j = col, value = round(printed[[col]], 5))
checks$printed <- check_columns(printed, old, "regional at five decimals", keys)
all_auto <- wide[scope == "recounted"]
setnames(all_auto, pools$pair, sub("^[bs][12]_", "pool_", pools$pair))
checks$L2 <- check_columns(all_auto, fread(file.path(source, "verify/results/four_dna_concordant_L2_all.tsv")),
          "19-autosome unrounded concordance", c("scheme", "age", "form", "contrast"), tolerance = 1e-10)
stopifnot(all(all_auto$n == 4752), all(y[scheme == "dna", fold != train]))

# Freeze the weight inputs independently of the review's effects. Tolerance
# follows chapter 49's optimized weight comparison. All positive masses exact
# as membership decisions, including windows with multiple active weights.
for (fit in c("main_original", "main_dna", "remote_dna")) {
  r <- as.data.table(readRDS(file.path("49_four_dna/connected/fits", paste0(fit, "_weights.rds"))))[policy == "all"]
  prior <- as.data.table(read_parquet(file.path("../investigations/four_dna/results",
                                               paste0(fit, "_weights.parquet"))))[policy == "all"]
  fields <- c("lowM_lowK", "lowM_highK", "highM_lowK", "highM_highK")
  keys <- c("landmark", "train")
  checks[[fit]] <- check_columns(r, prior, fit, keys, fields, tolerance = 1e-9)
  for (field in fields) {
    r[[field]] <- r[[field]] > 0
    prior[[field]] <- prior[[field]] > 0
  }
  checks[[paste0(fit,"_support")]] <- check_columns(r, prior, paste(fit, "positive"),
                                                     keys, fields)
}
write_comparisons(checks, "93b2.tsv")
