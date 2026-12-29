source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_protocol/tables"
study <- "../investigations/polycomb"
logs <- file.path(study, "logs")
archive <- file.path(reference, "records")
source("29_protocol/command_words.R")
fresh <- function(name) read_history(file.path(out, paste0(name, ".tsv")))
prior <- function(name) read_history(file.path(archive, paste0(name, ".tsv")))
normalize_flags <- function(d, cols) {
  for (x in cols) d[, (x) := toupper(get(x))]
  d
}

root <- "verification/chromatin/early_protocol"
cdir <- file.path(root, Sys.getenv("BAP1_CURRENT_COMPARISON", "pass1"))
adir <- file.path(root, Sys.getenv("BAP1_ORIGINAL_COMPARISON", "archived2"))
recent <- record(cdir, "all_tables.tsv")
historical <- record(adir, "recovered.tsv")
table_set <- new("early_targets.tsv")

# 1. The nine recorded replays used the final programs and top-level
# result paths. Check the complete ledger, including the two code hashes.
previous <- rbindlist(lapply(unique(table_set$command), function(name)
  record(archive, paste0("replay_", name, ".tsv"))))
compare_tables("29pr09_final", recent, previous, c("command", "file"))
stopifnot(nrow(recent) == 48L, all(recent$status == "identical_text"))

# 2. For seven jobs the complete recorded file set can be reconstituted.
# Compare every digest to the named historical release, including the
# first ridge run's own copies. No table tolerance or row sorting.
sha <- function(path) {
  if (!endsWith(path, ".gz")) return(digest::digest(file = path, algo = "sha256"))
  stream <- gzfile(path, "rb")
  on.exit(close(stream))
  bytes <- readBin(stream, "raw", n = 128L * 1024L^2)
  stopifnot(!length(readBin(stream, "raw", n = 1L)))
  digest::digest(bytes, algo = "sha256", serialize = FALSE)
}
targets <- table_set[complete == TRUE, .(command, script, recorded_code, file, original_path)]
targets[, target := sub("^results/", "", original_path)]
targets[, recorded := vapply(file.path(study, original_path), sha, "")]
targets[, original_path := NULL]
wanted <- names(targets)
compare_tables("29pr09_original", historical[, ..wanted], targets, c("command", "file"))
common <- merge(recent, historical, by = c("command", "script", "recorded_code", "file"),
                suffixes = c("_final", "_first"))
stopifnot(nrow(historical) == 40L, all(historical$agrees),
          nrow(common) == nrow(historical), all(common$top_level == common$recorded_final),
          all(common$reproduced_first == common$recorded_first),
          all(common$matches_top_level == (common$command != "ridge")))
print(common[, .(outputs = .N, original_version = sum(agrees),
                 unchanged_from_first = sum(matches_top_level)), by = command])

# 3. Confirm which training rows changed. Earlier and revised files are
# both observations here, compared separately with each other and with
# the R fits. Do not use either source table to generate predictions.
ridge1 <- old("screen_first/training_active_ridge.tsv")
ridge2 <- old("training_active_ridge.tsv")
by <- c("model", "outcome")
removed <- ridge1[!ridge2, on = by]
unchanged <- ridge1[ridge2, on = by, nomatch = NULL]
compare_tables("29pr09_shared", unchanged[, names(ridge1), with = FALSE], ridge2, by)
retired <- new("ridge_release_changes.tsv")
compare_tables("29pr09_ridge_removed", retired[, names(removed), with = FALSE], removed, by,
               c("q2", "rho", "mae"), atol = 2e-11, thresholds = list(q2 = 0, rho = 0))
stopifnot(nrow(removed) == 10L, nrow(unchanged) == 410L)
print(retired[, .(n = .N, min_change = min(apparent_increment), max_change = max(apparent_increment)), by = model])
cat("The two early non-CG analyses have no recoverable version of their original entry program.\n")
