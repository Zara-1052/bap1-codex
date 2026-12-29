# 29_protocol/section_29pr02_execution_records.R
# Did each reported analysis finish, and which script version was called?
# Unit    one recorded shell invocation and the files identified at launch
# Inputs  original Polycomb .log files, path definitions and 29pr01 code hashes
# Outputs execution records, versioned entry scripts and checksums of contemporaneous code
# From research/R in mariner_env run
# Rscript 29_protocol/section_29pr02_execution_records.R

library(data.table)
setDTthreads(1L)
original <- "../investigations/polycomb"
logs <- file.path(original, "logs")
out <- "29_protocol/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
source("29_protocol/command_words.R")
current <- fread(file.path(out, "sync.tsv"))[component == "code"]
paths <- sort(list.files(logs, pattern = "[.]log$", full.names = TRUE), method = "radix")

# 1. A logging wrapper saved the working directory and actual arguments,
# then a sequence of checksums and finally the stage output. A completed
# sample can appear even inside a job missing its final exit line.
first <- readLines(file.path(logs, "raw_adult.log"), warn = FALSE)
print(first[1:3])
cat(sum(grepl("SRR37101551 alignment exit 0", first)), "completed alignment message. Terminal record",
    startsWith(tail(first, 1), "exit "), "\n")
print(normalize_command(trimws(sub("^run ", "", first[3]))))

# 2. Admit only logs written in this format. Headers list all available
# study programs, including many that the command never invoked. The
# direct entry list requires an exact argument naming the program.
read_execution <- function(file) {
  lines <- readLines(file, warn = FALSE, skipNul = TRUE)
  if (length(lines) < 3L || !startsWith(lines[2], "cwd ") || !startsWith(lines[3], "run "))
    return(NULL)
  command <- trimws(sub("^run ", "", lines[3]))
  normalized <- normalize_command(command)
  label <- tools::file_path_sans_ext(basename(file))
  last <- tail(lines, 1)
  terminal <- grepl("^exit [0-9]+ at [^ ]+$", last)
  code <- if (terminal) as.integer(strsplit(last, " ", fixed = TRUE)[[1]][2]) else NA_integer_
  status <- if (!terminal) "without exit record" else if (code == 0L) "completed" else "failed"

  header <- lines[-(1:3)]
  signatures <- grepl("^[0-9a-f]{64}  .+$", header)
  prefix <- header[seq_len(which(!c(signatures, FALSE))[1] - 1L)]
  locations <- substring(prefix, 67L)
  script <- dirname(locations) == file.path(recorded_roots[["PC"]], "code")
  if (!any(script)) stop("No code snapshot in ", file)
  stamps <- data.table(label, program = basename(locations), sha = substr(prefix, 1L, 64L),
                       study = script, core = grepl("/code/core/", locations, fixed = TRUE),
                       direct = locations %in% command_words(command))
  cohort <- stamps[study == TRUE]
  if (anyDuplicated(cohort$program)) stop("Duplicate checksum row in ", file)
  snapshot <- paste(cohort[order(program), paste(program, sha)], collapse = "\n")
  fingerprint <- digest::digest(charToRaw(snapshot), algo = "sha256", serialize = FALSE)
  record <- data.table(label, started = lines[1], ended = if (terminal) sub("^.* at ", "", last) else NA_character_,
                       exit = code, state = status, cwd = sub("^cwd ", "", lines[2]),
                       command, normalized, n_script_checksums = nrow(cohort), script_set_sha = fingerprint,
                       relative_path = file.path("logs", basename(file)))
  programs <- cohort[paste0("$PC/code/", program) %in% strsplit(normalized, " ", fixed = TRUE)[[1]]]
  if (nrow(programs)) {
    now <- current$sha256[match(file.path("code", programs$program), current$path)]
    programs <- programs[, .(label, started = lines[1], exit = code, program, script_sha = sha,
                              agrees_with_current = !is.na(now) & now == sha)]
  } else programs <- NULL
  list(call = record, entry = programs, checksums = stamps)
}
jobs <- lapply(paths, read_execution)
skipped <- paths[vapply(jobs, is.null, TRUE)]
unstructured <- data.table(file = basename(skipped), first_line = vapply(skipped, readLines, "", n = 1))
print(unstructured)
executions <- rbindlist(lapply(jobs, "[[", "call"))
entries <- rbindlist(lapply(jobs, "[[", "entry"))
versions <- rbindlist(lapply(jobs, "[[", "checksums"))
setorder(executions, started, label)
stopifnot(!anyDuplicated(executions$label))
print(executions[, .N, by = state])
print(entries[, .N, by = agrees_with_current])

# 3. Preserve failed and partial invocations as separate evidence. The
# command text remains data. No archival commands are executed here.
fwrite(executions, file.path(out, "executions.tsv"), sep = "\t", na = "NA")
fwrite(entries, file.path(out, "entry_scripts.tsv"), sep = "\t", na = "NA")
fwrite(versions, file.path(out, "launch_hashes.tsv.gz"), sep = "\t")
fwrite(unstructured, file.path(out, "other_logs.tsv"), sep = "\t")
cat(sum(versions$study | versions$core), "source hashes and", nrow(entries), "entry records saved in", out, "\n")
print(versions[!study & !core, .(label, program)])
