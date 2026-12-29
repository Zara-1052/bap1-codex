# 21_variant/section_21e_balance.R
# Does the arm-level association survive balance on the starting state?
# Unit: paired arms in the strongest fifth of one chromatin split,
# weighted by the fitted probability of the opposite orientation.
# Inputs: 21c measurements, 21d chromosome draws.
# Outputs: tables/balanced.tsv, balance_checks.tsv.gz and weights/*.rds
# plus the corresponding number-based comparison under tables/historical.
# Working directory: research/R
# Rscript 21_variant/section_21e_balance.R

library(data.table)
setDTthreads(1L)
source("21_variant/arm_measurements.R")
source("21_variant/arm_effects.R")
source("21_variant/oriented_effects.R")
source("21_variant/arm_balance.R")
arm_dir <- Sys.getenv("BAP1_ARM_DIR", file.path(Sys.getenv("TMPDIR",tempdir()), "bap1_arms"))
out <- "21_variant/tables"
draws <- as.matrix(fread(file.path(out,"chromosome_draws.tsv.gz")))
selectors <- c("atac","ac","ub","z")

# 21e.1  Trace the main 2–5 kb question at a single split ----
# Split A H2AK119ub chooses the arm. Chromatin controls from B and
# DNA controls from batch A describe its initial state. DNA batch B
# supplies an outcome without reusing the DNA baseline observations.
example <- read_effects(arm_dir,"lineage",3L)
selected <- example[abs(ub_A) >= quantile(abs(ub_A),.8) & ub_A != 0]
features <- balance_features(selected,"B","A")
weights <- overlap_weights(selected$ub_A, features)
print(head(weights$balance[order(-abs(unweighted))]))
cat("Selected", nrow(selected), "effective number", weights$ess, "\n")
if (weights$supported) {
  inspection <- weighted_dna(selected, selected$ub_A, weights, "B", draws)
  print(inspection[, .(outcome, effect, chr025, chr975, ctrl1, mut1, ctrl3, mut3)])
}
rm(example, selected, features, weights)

# 21e.2  Vary baseline and concurrent-response controls ----
# Positive means that the selected arm changes more. The optional adjustment
# for other marks can remove a real biological association as well as
# confounding. Keep its target population and support checks separate.
designs <- data.table(model = c("baseline","baseline_DNA","other_marks","baseline_DNA","other_marks"),
                      dna_control = c(NA_character_,"A","A","B","B"),
                      dna_test = c("both","B","B","A","A"))
fit_selector <- function(data, b, mark, training, destination) {
  score <- data[[paste0(mark,"_",training)]]
  threshold <- as.numeric(quantile(abs(score), .8, type = 7L))
  keep <- which(abs(score) >= threshold & score != 0)
  chosen <- data[keep]
  score <- score[keep]
  saved <- data.table(id = chosen$id, orientation = sign(score))
  rows <- diagnostics <- fits <- list()
  for (i in seq_len(nrow(designs))) {
    model <- designs$model[i]
    batch <- if (is.na(designs$dna_control[i])) NULL else designs$dna_control[i]
    test <- designs$dna_test[i]
    extra <- if (model == "other_marks") setdiff(balance_marks, mark) else character()
    terms <- balance_features(chosen, other_half[[training]], batch, extra)
    result <- overlap_weights(score, terms)
    label <- data.table(reference = "lineage", band = b, selector = mark, chip_split = training,
                        threshold = threshold, model = model, dna_test = test, imbalance = result$imbalance,
                        intercept = abs(result$intercept), ess_ratio = result$ess / length(score),
                        supported = result$supported)
    diagnostics[[i]] <- cbind(result$balance,label)
    fits[[i]] <- cbind(label, iterations = result$fit$iterations, converged = result$fit$converged,
                       fallback = result$fit$fallback)
    saved[, (paste0(model,"_",test)) := result$w]
    if (result$supported) {
      estimates <- weighted_dna(chosen,score,result,test,draws)
    } else {
      # Unsupported comparisons have no estimated effect, even if the
      # algorithm can produce a numerical weighted mean.
      estimates <- data.table(N = length(score), ESS = result$ess, max_weight = max(result$w),
                              outcome = dna_ends)
      print(label)
    }
    rows[[i]] <- cbind(label,estimates)
  }
  saveRDS(saved,file.path(destination,"weights",paste0(b,"_",mark,"_",training,".rds")))
  list(estimates = rbindlist(rows,fill=TRUE), diagnostics = rbindlist(diagnostics), fits = rbindlist(fits))
}

# 21e.3  Check every fold and the earlier numbering convention ----
# A comparison needs ESS ≥500 and ≥2% of selected sites, maximum absolute
# residual imbalance below .005 and absolute orientation mean below .0001.
for (historical in c(FALSE,TRUE)) {
  destination <- if (historical) file.path(out,"historical") else out
  dir.create(file.path(destination,"weights"),recursive=TRUE,showWarnings=FALSE)
  comparisons <- list()
  for (b in distance_bands$band) {
    data <- read_effects(arm_dir,"lineage",b,historical)
    for (mark in selectors) {
      for (training in c("A","B")) {
        cat(format(Sys.time()), "band", b, mark, training, "historical", historical, "\n")
        result <- fit_selector(data,b,mark,training,destination)
        comparisons[[paste(b,mark,training)]] <- result
      }
    }
    rm(data)
    gc()
  }
  effects <- rbindlist(lapply(comparisons,"[[","estimates"), fill = TRUE)
  diagnostics <- rbindlist(lapply(comparisons,"[[","diagnostics"))
  fits <- rbindlist(lapply(comparisons,"[[","fits"))
  print(effects[selector == "ub" & model == "baseline_DNA",
                .(n = unique(N), mean_difference = mean(effect),
                  minimum = min(effect), maximum = max(effect)), by = .(band,outcome)])
  fwrite(effects,file.path(destination,"balanced.tsv"),sep="\t",na="NA")
  fwrite(diagnostics,file.path(destination,"balance_checks.tsv.gz"),sep="\t",na="NA")
  fwrite(fits,file.path(destination,"fit_checks.tsv"),sep="\t")
  cat("Saved weighted estimates and support diagnostics under",destination,"\n")
}

# 21e.4  Quantify consequences of using sequencing runs to split controls ----
keys <- c("reference","band","selector","chip_split","model","dna_test","outcome")
old <- fread(file.path(out,"historical/balanced.tsv"))
new <- fread(file.path(out,"balanced.tsv"))
keep <- c(keys,"effect","ESS","supported")
changes <- merge(old[, ..keep],new[, ..keep],by=keys,suffixes=c("_number","_run"))
changes[, effect_change := effect_run - effect_number]
changes[, support_changed := supported_run != supported_number]
print(changes[, .(n = .N, changed_support = sum(support_changed),
                  max_absolute_change = max(abs(effect_change),na.rm=TRUE)), by = outcome])
fwrite(changes,file.path(out,"balance_changes.tsv"),sep="\t",na="NA")
