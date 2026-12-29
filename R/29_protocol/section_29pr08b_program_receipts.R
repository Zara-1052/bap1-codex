# 29_protocol/section_29pr08b_program_receipts.R
# Did the final source pass its syntax and initial-directory checks?
# Unit    one file at a recorded check, then one availability test for a clean Shipman directory
# Inputs  29pr01 inventory, original syntax logs, final programs, historical Shipman source
# Outputs historical script counts, current syntax outcomes and isolated directory results
# From research/R in mariner_env run
# Rscript 29_protocol/section_29pr08b_program_receipts.R

library(data.table)
setDTthreads(1L)
original <- "../investigations/polycomb"
logs <- file.path(original, "logs")
out <- "29_protocol/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
retained <- file.path(work, "retained/polycomb")
manifest <- fread(file.path(out, "sync.tsv"))[component == "code"]
dest <- file.path(out, "documents")
dir.create(dest, showWarnings = FALSE)
python <- file.path(work, "environments/astra/bin/python")
tmp <- Sys.getenv("TMPDIR")
if (!nzchar(tmp)) stop("Set TMPDIR for the isolated directory test")
source_logs <- c("script_syntax", "source_syntax", "verified_syntax", "loop_path_syntax", "closed_jobs")

# 1. Keep the actual file set at each check. The final closure records
# hashes again but runs document and command checks instead of parsers.
snapshots <- rbindlist(lapply(source_logs, function(label) {
  lines <- readLines(file.path(logs, paste0(label, ".txt")))
  stopifnot(startsWith(tail(lines, 1L), "exit 0 at "))
  coded <- grep("^[0-9a-f]{64}  .*/polycomb/code/[^/]+$", lines, value = TRUE)
  data.table(label, run = lines[1], path = file.path("code", basename(coded)),
             recorded = substr(coded, 1, 64))
}))
snapshots[manifest, on = "path", current := i.sha256]
snapshots[, same := recorded == current]
snapshots[, language := tools::file_ext(path)]
print(snapshots[, .(files = .N, changed = sum(!same)), by = label])
fwrite(snapshots, file.path(dest, "syntax_snapshots.tsv.gz"), sep = "\t", na = "NA")

# 2. Parse the present study programs as text. Bash -n, R parse and
# Python's AST parser all stop before executing an analysis. The three
# C++ readers have separate compilation and output checks.
programs <- copy(manifest)
programs[, language := tools::file_ext(path)]
programs[, parsed := NA]
for (i in which(programs$language == "R")) {
  parsed <- tryCatch({ parse(file = file.path(original, programs$path[i]), keep.source = FALSE)
                       TRUE }, error = function(e) FALSE)
  set(programs, i, "parsed", parsed)
}
for (i in which(programs$language == "sh")) {
  status <- system2("bash", c("-n", shQuote(file.path(original, programs$path[i]))))
  set(programs, i, "parsed", status == 0L)
}
script <- paste("import ast, pathlib, sys",
                "for f in sys.argv[1:]:",
                "    ast.parse(pathlib.Path(f).read_text(), filename=f)",
                "    print(f)", sep = "\n")
py <- file.path(original, programs[language == "py", path])
names <- system2(python, c("-c", shQuote(script), shQuote(py)), stdout = TRUE)
if (!is.null(attr(names, "status"))) stop("Inspect Python file ", py[length(names) + 1L])
programs[language == "py", parsed := file.path(original, path) %in% names]
if (any(!programs$parsed, na.rm = TRUE)) {
  print(programs[parsed == FALSE])
  stop("Review syntax")
}
print(programs[, .(files = .N, syntax = sum(parsed, na.rm = TRUE)), by = language])
fwrite(programs, file.path(dest, "current_syntax.tsv"), sep = "\t", na = "NA")

# 3. Test only the directory setup in a fresh path for each version.
# The older script assumed another step had created it. No acquisition
# or processing command runs, and neither original script is changed.
check_directory <- function(path) {
  trial <- tempfile("source_test_", tmpdir = tmp)
  stopifnot(dir.create(trial))
  lines <- readLines(file.path(original, path))
  setup <- c('mkdir -p "$PCWORK/assay_controls"', 'cd "$PCWORK/assay_controls"')
  commands <- lines[lines %in% setup]
  stopifnot(tail(commands, 1L) == setup[2L])
  code <- paste(c("set -eu", commands, 'test "$PWD" = "$PCWORK/assay_controls"'), collapse = "\n")
  status <- system2("bash", c("-c", shQuote(code)), env = paste0("PCWORK=", shQuote(trial)), stderr = FALSE)
  data.table(source = path, creates_directory = setup[1L] %in% commands,
             exists = dir.exists(file.path(trial, "assay_controls")), exit = status)
}
methods <- c("earlier/rebuild/shipman_sources.sh", "code/shipman_sources.sh")
access <- rbindlist(lapply(methods, check_directory))
print(access)
fwrite(access, file.path(dest, "directory_test.tsv"), sep = "\t")
cat("Syntax and directory checks saved in", dest, "\n")
