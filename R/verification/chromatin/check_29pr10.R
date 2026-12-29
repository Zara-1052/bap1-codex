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

# Navigation only. A source can have several roles. The old invocation
# and arguments remain visible next to all candidate sections for that
# source. This crosswalk does not itself verify a measurement.
folder <- "verification/chromatin/driver_history"
org <- "investigations/polycomb/code/"
global <- read_history("verification/coverage.tsv")
team <- read_history("verification/chromatin/coverage.tsv")
columns <- c("source", "responsibility", "section", "output", "evidence", "status", "limits")
all <- rbindlist(list(team[, ..columns], global[, ..columns]), use.names = TRUE)
roles <- unique(all[startsWith(source, org) & !is.na(section)], by = c("source", "responsibility", "section"))
roles[, program := sub("^investigations/polycomb/code/", "", source)]
setorder(roles, program, section, responsibility)
missing <- roles[!file.exists(section) | !file.exists(output) | !file.exists(evidence)]
if (nrow(missing)) {
  print(missing[, .(source, section, output, evidence)])
  stop("Inspect broken evidence paths")
}
links <- roles[, .(sections = paste(unique(section), collapse = "|")), by = program]

# 1. Include every explicit program, including nested R paths behind a
# launcher and each compiled source. Preserve all alternative editions.
editions <- record(folder, "all_phases.tsv.gz")
changes <- record(folder, "esc_options.tsv.gz")
sources_in <- function(s) {
  p <- regmatches(s, gregexpr("/polycomb/code/[A-Za-z0-9_]+[.](R|py|sh|cpp)", s, perl = TRUE))
  lapply(p, basename)
}
expand <- function(d) {
  ids <- sources_in(d$command)
  if (any(!lengths(ids))) stop("Inspect ", d$command[which(!lengths(ids))[1]])
  s <- d[rep(seq_len(nrow(d)), lengths(ids))]
  s[, program := unlist(ids)]
  s
}
all_actions <- expand(editions)
options <- expand(changes)
planned <- all_actions[version == max(version)]
current <- fresh("final_commands")
planned[current, on = "step", c("status", "examples") := list(i.status, i.examples)]
planned[default == FALSE, status := "optional"]
if (anyNA(planned$status)) stop("Missing final action")
planned[links, on = "program", sections := i.sections]
historical <- all_actions[!planned, on = "command"]
historical <- historical[, .(earliest_edition = min(version), last_edition = max(version)),
                         by = .(phase, command, program)]
historical[links, on = "program", sections := i.sections]
unique_options <- options[!all_actions, on = "command"]
unique_options <- unique(unique_options[, .(phase, coverage, command, program)])
unique_options[links, on = "program", sections := i.sections]

# 2. Each measured launch is identified separately. A changed command
# version is not equated with a current script, even if both are linked
# to the same numbered scientific section.
entries <- fresh("entry_scripts")
execution <- fresh("executions")
versions <- fresh("expanded/launch_versions")
entries[execution, on = "label", c("state", "normalized") := list(i.state, i.normalized)]
entries[versions, on = c(program = "program", script_sha = "sha"), exact_source := i.path]
entries[links, on = "program", sections := i.sections]
for (s in list(planned, historical, unique_options, entries)) {
  if (anyNA(s$sections)) {
    print(unique(s[is.na(sections), program]))
    stop("Review unassigned source")
  }
}
actual <- entries[, .(executed = .N, completed = sum(state == "completed"),
                      without_copy = sum(is.na(exact_source))), by = program]
programs <- unique(rbind(links[, .(program)], actual[, .(program)]))
programs[actual, on = "program", c("executed", "completed", "without_copy") :=
            list(i.executed, i.completed, i.without_copy)]
programs[, current_default := program %in% planned[default == TRUE, program]]
programs[, optional := program %in% planned[default == FALSE, program]]
programs[, earlier := program %in% historical$program]
programs[, esc_alternative := program %in% unique_options$program]
programs[links, on = "program", sections := i.sections]
stopifnot(!anyNA(programs$sections), uniqueN(planned[default == TRUE, step]) == 444L,
          uniqueN(planned[default == FALSE, step]) == 29L)
fwrite(planned, file.path(folder, "final_to_R.tsv"), sep = "\t", na = "NA")
fwrite(historical, file.path(folder, "earlier_to_R.tsv"), sep = "\t", na = "NA")
fwrite(unique_options, file.path(folder, "esc_to_R.tsv"), sep = "\t", na = "NA")
fwrite(entries, file.path(folder, "entries_to_R.tsv"), sep = "\t", na = "NA")
fwrite(programs, file.path(folder, "programs.tsv"), sep = "\t", na = "NA")
fwrite(roles, file.path(folder, "roles.tsv"), sep = "\t", na = "NA")
print(planned[, .(commands = uniqueN(step), references = .N, programs = uniqueN(program)), by = default])
cat(nrow(entries), "direct launch references,", nrow(programs), "total role-bearing source programs,",
    nrow(roles), "roles. Output", folder, "\n")
