# verification/chromatin/replay_29pr_plans.R
# Independently test the original shell expansions in private print-only copies.
# No analysis command, acquisition, environment file or taskset is run.
# Run Rscript verification/chromatin/replay_29pr_plans.R from research/R.
library(data.table)
setDTthreads(1L)
source("29_protocol/command_words.R")
out <- "29_protocol/tables"
drivers <- fread(file.path(out, "driver_versions.tsv"))
phases <- fread(file.path(out, "driver_phases.tsv"))
where <- "verification/chromatin/driver_history"
dir.create(where, recursive = TRUE, showWarnings = FALSE)
private <- Sys.getenv("TMPDIR")
if (!nzchar(private)) stop("Use a private TMPDIR for print-only copies")
temp <- tempfile("driver_", tmpdir = private)
stopifnot(dir.create(temp))
original <- "../investigations/polycomb"

# 1. Use the recorded variable values for historical strings only. Do
# not source env.sh, change the process directory or allow job execution.
# The archived printouts selected CPU 0. Its value is a scheduling field.
settings <- c(recorded_roots, WORK = "/data2/codex/work")
for (name in names(settings)) do.call(Sys.setenv, setNames(list(settings[[name]]), name))
Sys.unsetenv(c("CONWAY_COVERAGE", "CONWAY_REFERENCE", "MM10_FULL_INDEX"))
print_only <- function(version, file, digest) {
  path <- file.path(original, file)
  stopifnot(identical(digest::digest(file = path, algo = "sha256"), digest))
  lines <- readLines(path)
  body <- which(lines == "    local report=$PC/logs/$last.log")
  end <- which(lines == "pc_run() {")
  stopifnot(length(body) == 1L, length(end) == 1L, body < end,
            lines[body - 1L] == "    if [[ $plan == plan ]]; then return; fi")
  lines[(body - 1L):(end - 2L)] <- "    return"
  lines <- lines[!startsWith(lines, "source ") & !startsWith(lines, "cd ") &
                 !grepl("mkdir -p", lines, fixed = TRUE)]
  lines[startsWith(lines, "plan=")] <- "plan=plan"
  lines[startsWith(trimws(lines), "pin=")] <- "    pin=0"
  lines[startsWith(trimws(lines), "result=$(")] <- "        exit 99"
  lines[startsWith(trimws(lines), "[[ $(awk ")] <- "            exit 99"
  # The only remaining command substitution is integer arithmetic.
  stopifnot(!any(grepl("[$][(][^(]", lines)),
            !any(grepl("^ *(source |cd |bash |exec |curl |mv |rm |mkdir )", lines)))
  dest <- file.path(temp, paste0("edition", version, ".sh"))
  writeLines(lines, dest)
  stopifnot(system2("bash", c("-n", dest)) == 0L)
  dest
}
copies <- mapply(print_only, drivers$version, drivers$source, drivers$sha256, USE.NAMES = FALSE)

# 2. Expand all named phases, including ub and complete when they ceased
# to be default. A single printout represents each checkpoint repetition.
expand_phase <- function(version, phase, coverage = NA_integer_) {
  file <- copies[version]
  args <- c(file, phase, "check", "plan")
  value <- if (is.na(coverage)) character() else paste0("CONWAY_COVERAGE=", coverage)
  lines <- system2("bash", args, env = value, stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(lines, "status"))) {
    print(tail(lines))
    stop("Inspect driver ", version, " section ", phase)
  }
  i <- which(startsWith(lines, "check_"))
  other <- lines[!startsWith(lines, "check_")]
  if (!length(i) || any(!startsWith(other, "  Repeat "))) stop("Inspect output ", file)
  next_line <- c(lines, "")[i + 1L]
  data.table(version, phase, coverage, sequence = seq_along(i), step = sub(" .*", "", lines[i]),
             command = trimws(sub("^[^ ]+ ", "", lines[i])),
             repeat_rule = ifelse(startsWith(next_line, "  Repeat "), trimws(next_line), NA_character_))
}
stages <- list()
for (v in drivers$version) {
  file <- copies[v]
  names <- phases[version == v & default == TRUE][order(sequence), phase]
  original_help <- system2("bash", c(file, "help", "check", "plan"), stdout = TRUE)
  stopifnot(identical(trimws(grep("^  ", original_help, value = TRUE)), names))
  calls <- phases[version == v, phase]
  programs <- rbindlist(lapply(calls, function(x) expand_phase(v, x)))
  programs[, default := phase %in% names]
  stages[[v]] <- programs
  cat(v, drivers$source[v], sum(programs$default), "default steps and",
      sum(!programs$default), "other steps\n")
}
stages <- rbindlist(stages)
fwrite(stages, file.path(where, "all_phases.tsv.gz"), sep = "\t", na = "NA")

# 3. Exercise each alternate ESC limit where that interface was available.
# The two earliest editions had a single full-coverage request.
esc <- list()
for (v in 3:nrow(drivers)) {
  boundaries <- if (v == 3L) c(29L, 43L, 49L, 61L) else c(13L, 14L, 29L, 43L, 49L, 61L)
  for (threshold in boundaries) {
    terms <- lapply(c("conway_reads", "conway_test"), function(x) expand_phase(v, x, threshold))
    esc[[length(esc) + 1L]] <- rbindlist(terms)
  }
}
expanded <- rbindlist(esc)
fwrite(expanded, file.path(where, "esc_options.tsv.gz"), sep = "\t", na = "NA")
cat(nrow(stages), "all phases and", nrow(expanded), "extra calls across ESC options\n")
