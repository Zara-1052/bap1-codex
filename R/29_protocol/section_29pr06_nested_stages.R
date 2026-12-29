# 29_protocol/section_29pr06_nested_stages.R
# Which individual analyses finished when a grouped command failed or was interrupted?
# Unit    one intended stage inside one historical group of related analyses
# Inputs  29pr02 command records and original stage labels
# Outputs separate intended, observed and retried steps, grouped by scientific role
# From research/R in mariner_env run
# Rscript 29_protocol/section_29pr06_nested_stages.R

library(data.table)
setDTthreads(1L)
original <- "../investigations/polycomb"
logs <- file.path(original, "logs")
out <- "29_protocol/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
source("29_protocol/command_words.R")
jobs <- read_history(file.path(out, "executions.tsv"))

# 1. A completed adult profile triggered 20 independent analytical
# calls. The first label is the default, but the wrapper allowed a
# restart at an indicated step. Compare exact programs and arguments.
adult <- c(fragment = "fragment_quant.py adult", raw = "raw_stats.py adult",
           input = "precision_input.py adult", fit_adult = "precision_models.R adult",
           results_adult = "precision_summary.py adult", fit_interaction = "precision_models.R interaction",
           results_interaction = "precision_summary.py interaction", age = "age_interaction.py raw",
           scales = "age_scales.py raw", sidecounts = "side_counts.py adult",
           sideeffects = "side_inference.py raw", sideoccurrence = "side_sites.py raw",
           conditional = "conditional_shift.py raw", plot = "plot_timing.py raw",
           gene = "gene_fragments.py adult", geneage = "gene_fragments.py age",
           coding = "coding_counts.py adult", models = "coding_models.R adult",
           contrasts = "coding_contrasts.py adult", paper = "paper_examples.py adult")
planned <- function(parent, prefix, commands) {
  if (anyDuplicated(names(commands))) stop("Duplicate child label in ", parent)
  data.table(parent, step = names(commands), sequence = seq_along(commands),
             label = paste0(prefix, "_", names(commands)), requested = unname(commands))
}
main <- planned("adult_driver", "adult_complete", adult)
print(main[step %in% c("fragment", "fit_adult", "fit_interaction", "sideeffects", "paper")])

# 2. H3K4me3 used a limited panel. The normal comparison started from
# reference counts. Keep their exclusions explicit. The first me1
# attempt stopped during fragment preparation and left nine steps unrun.
marker_steps <- function(mark) {
  commands <- c(fragment = "fragment_quant.py", raw = "raw_stats.py", gene = "gene_fragments.py",
                paper = "paper_examples.py", coding = "coding_counts.py", models = "coding_models.R",
                contrasts = "coding_contrasts.py", sides = "me1_sides.py", sideeffects = "me1_sides.py")
  values <- setNames(paste(commands, mark), names(commands))
  values["sides"] <- paste(values["sides"], "count")
  values["sideeffects"] <- paste(values["sideeffects"], "read")
  if (mark == "k4") {
    values["fragment"] <- "fragment_quant.py k4 --partial"
    values <- values[c("fragment", "gene", "coding", "contrasts")]
  }
  if (mark == "normal") {
    values["fragment"] <- "coding_counts.py reference"
    values <- values[!names(values) %in% c("raw", "gene")]
  }
  if (mark == "me1") values <- c(values, release = "coding_joint.py release")
  values
}
markers <- rbind(planned("ac_driver", "ac_complete", marker_steps("ac")),
                 planned("k4_driver", "k4_complete", marker_steps("k4")),
                 planned("normal_marker_stages", "normal_complete", marker_steps("normal")),
                 planned("me1_driver", "me1_complete", marker_steps("me1")),
                 planned("me1_second_driver", "me1_retry", marker_steps("me1")))

# 3. The reserved-chromosome series included prediction checks, which
# the combined analysis omitted. The contact test requires a successful
# build first. The reserved group continued after the failed branch fit.
validation <- function(population) {
  scripts <- c(joint = "joint", split = "k36split", scales = "scales", genes = "genes_link",
               count_check = "count_validation", historic_units = "gene_units",
               external = "external_response", branches = "branches", forecast = "forecast")
  steps <- setNames(paste0(scripts, ".py ", population), names(scripts))
  if (population != "all")
    steps <- c(steps, ridge = paste("models.py", population, "ridge"), tree = paste("models.py", population, "tree"))
  c(steps, contacts = paste("partners.py", population, "--step build"),
    contacttest = paste("partners.py", population, "--step test"))
}
reserved <- planned("reserved", "holdout_reserved", validation("holdout"))
pooled <- planned("pooled", "all_combined", validation("all"))
contact <- c(maps_holdout = "pif_maps.py holdout", test_holdout = "pif_test.py holdout",
             tail_holdout = "pif_tail.py holdout", compare_holdout = "pif_compare.py holdout",
             test_all = "pif_test.py all", tail_all = "pif_tail.py all", compare_all = "pif_compare.py all")
tests <- planned("pif_reserved", "pif_final", contact)

# 4. Follow-up measurements continued after individual failures. A
# missing import stopped pif_spread before permutations were available.
# The later run remains separately traceable, as does the branch refit.
names <- c("zic_sites", "plot_zic", "pif_spread", "k36_sensitivity", "ring",
           "laas_compare", "laas_predict", "shipman_test", "quiet_rna")
commands <- setNames(paste0(names, ".py"), names)
commands["laas_compare"] <- "laas_compare.py all"
locus <- planned("checks_locus", "verified", commands)
steps <- rbind(main, markers, reserved, pooled, tests, locus)
steps[jobs, on = "label", c("state", "call", "started", "ended") :=
        list(i.state, sub("^.*[$]PC/code/", "", i.normalized), i.started, i.ended)]
steps[is.na(state), state := "not reached"]
wrong <- steps[!is.na(call) & requested != call]
if (nrow(wrong)) {
  print(wrong)
  stop("Inspect command differences")
}
steps[label == "verified_pif_spread", later := "pif_spread_recheck"]
steps[label == "holdout_reserved_branches", later := "holdout_branches_supported"]
steps[parent == "me1_driver", later := paste0("me1_retry_", step)]
steps[jobs, on = c(later = "label"), c("later_state", "later_call") :=
        list(i.state, sub("^.*[$]PC/code/", "", i.normalized))]
stopifnot(all(steps[!is.na(later), requested == later_call & later_state == "completed"]))
summary <- steps[, .(intended = .N, completed = sum(state == "completed"),
                     failed = sum(state == "failed"), interrupted = sum(state == "without exit record"),
                     unrun = sum(state == "not reached"), subsequent = sum(!is.na(later_state))), by = parent]
print(summary)
fwrite(steps, file.path(out, "individual_jobs.tsv"), sep = "\t", na = "NA")
fwrite(summary, file.path(out, "grouped_jobs.tsv"), sep = "\t")
cat(nrow(steps), "stage records saved in", out, "\n")
