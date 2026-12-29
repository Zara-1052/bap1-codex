# 08_pool_models/section_08e_amount_tests.R
# When 5mCG and 5hmCG move in opposite directions, is the total stable?
# Unit: an autosomal gene or peak at its measured historical coordinates.
# Inputs: 07c counts and records, 08b pool fits, 08c Wald fits and 08d draws.
# Outputs: 08_pool_models/tables/{models,enrichment,joint,equivalence,unmoderated}.tsv
# plus paired decisions and equivalence results by interval and adjustment.
# Working directory: research/R
# Rscript 08_pool_models/section_08e_amount_tests.R

suppressPackageStartupMessages(library(dplyr))
source("08_pool_models/chromosome_risks.R")
source("shared/precision.R")
tables <- "08_pool_models/tables"
historical <- "08_pool_models/historical"
inputs <- "07_regional_counts/historical"
cutoff <- .05
margins <- c(.5, 1, 2)
draws <- readRDS(file.path(tables, "chromosome_draws.rds"))
read_model <- function(file) data.table::fread(file, data.table = FALSE, check.names = FALSE,
                                              na.strings = "NA", nThread = 1)
wald <- read_model(file.path(historical, "wald_coefficients.tsv.gz"))
meta <- read.delim("07_regional_counts/tables/adult_samples.tsv")

# 1. Carry the region identifier through every model. Each test family
# has a separate BH adjustment. Only share excludes low-denominator rows.
collect_models <- function(unit, adjustment, d) {
  fit <- read_model(file.path(historical, paste0(unit, "_", adjustment, "_models.tsv.gz")))
  models <- split(fit, paste(fit$mark, fit$method, sep = "_"))
  tests <- wald[wald$unit == unit & wald$design == adjustment, ]
  for (mark in c("mc", "hmc")) for (method in c("fixed", "scaled")) {
    z <- tests[tests$mark == mark, ]
    models[[paste(mark, method, sep = "_")]] <- data.frame(source_idx = z$source_idx, mark, method,
            beta = z$beta, p = z[[paste0("p_", method)]], q = z[[paste0("q_", method)]], delta = 100 * z$new_diff)
  }
  by_interval <- d[c("source_idx","chrom","start","end","name","Annotation","analysis","new_sites")]
  for (name in names(models)) {
    z <- models[[name]]
    ix <- match(d$source_idx, z$source_idx)
    stopifnot(!anyDuplicated(z$source_idx), all(z$source_idx %in% d$source_idx),
              max(abs(p.adjust(z$p, "BH") - z$q)) < 1e-7)
    by_interval[[paste0(name,"_q")]] <- z$q[ix]
    by_interval[[paste0(name,"_sign")]] <- sign(z$beta[ix])
    if (z$method[1] == "percent") by_interval[[paste0(z$mark[1],"_delta")]] <- z$delta[ix]
  }
  list(models = models, intervals = by_interval)
}

# 2. Examine one gene before counting calls. Its two modifications have
# separate numerators. Their sum generally omits some modified calls.
genes <- read_model(file.path(inputs, "adult_genes_records.tsv.gz"))
gene_tests <- collect_models("genes", "sex_batch", genes)
print(gene_tests$intervals %>% filter(name == "Bap1") %>%
  select(chrom, start, end, mc_delta, hmc_delta, modc_delta, share_delta, mc_edgeR_q, hmc_edgeR_q))

# Missing tests remain in the full family as p = 1. Compare both tails
# at a specified margin. One large tail probability rules out a call of
# equivalence. The smaller 90% interval checks this before BH adjustment.
test_margin <- function(total, margin, share_p) {
  available <- is.finite(total$beta)
  left <- (total$beta + margin) / total$se
  right <- (total$beta - margin) / total$se
  below <- above <- inside <- rep(1, nrow(total))
  below[available] <- pt(left[available], total$df[available])
  above[available] <- pt(right[available], total$df[available], lower.tail = FALSE)
  inside[available] <- pmax(pt(left[available], total$df[available], lower.tail = FALSE),
                             pt(right[available], total$df[available]))
  # For the joint claim require lower share AND equivalent total.
  list(raw = inside, total_inside = p.adjust(inside, "BH"),
       lower_share_inside = p.adjust(pmax(inside, share_p), "BH"),
       total_below = p.adjust(below, "BH"), total_above = p.adjust(above, "BH"))
}

# 3. Distinguish a point estimate close to zero from evidence that an
# effect falls within an interval. A gene can remain unresolved even with
# strong individual calls for more 5mCG and less 5hmCG.
equivalence <- function(unit, adjustment, input) {
  rows <- input$intervals
  total <- input$models$modc_percent
  stopifnot(identical(total$source_idx, rows$source_idx))
  share <- input$models$share_percent
  index <- match(rows$source_idx, share$source_idx)
  f <- share[index, ]
  share_p <- ifelse(is.na(f$beta), 1, pt(f$beta / f$se, f$df))
  out <- rows[c("source_idx","chrom","start","end","name","Annotation","analysis","new_sites","mc_delta","hmc_delta")]
  out$share_test <- !is.na(index)
  out$modc_delta <- total$delta
  out$share_delta <- f$delta
  out$share_lower_q <- p.adjust(share_p, "BH")
  out$total_hi <- total$beta + qt(.95, total$df) * total$se
  out$total_lo <- total$beta - qt(.95, total$df) * total$se
  out$edge_opposed <- with(rows, mc_edgeR_q < cutoff & hmc_edgeR_q < cutoff &
                                  mc_edgeR_sign > 0 & hmc_edgeR_sign < 0)
  sets <- list(all = rep(TRUE, nrow(rows)), clean = out$analysis, share_eligible = out$share_test,
               opposing_calls = out$edge_opposed, large = out$new_sites >= 1000)
  if (unit == "peaks") for (key in unique(out$Annotation)) sets[[key]] <- out$Annotation == key
  result <- old_display <- list()
  for (margin in margins) {
    q <- test_margin(total, margin, share_p)
    ci_inside <- is.finite(total$beta) & out$total_lo > -margin & out$total_hi < margin
    stopifnot(all(ci_inside == (q$raw < cutoff)))
    for (field in setdiff(names(q), "raw")) out[[paste0(field, "_q_", margin)]] <- q[[field]]
    same <- q$total_inside < cutoff
    greater <- q$total_above < cutoff
    smaller <- q$total_below < cutoff
    stopifnot(!any(same & (greater | smaller)))
    for (group in names(sets)) {
      keep <- sets[[group]]
      if (!any(keep)) next
      # Earlier display used only estimable fitted coefficients. Preserve
      # the omitted counts next to the correct all-interval mean count.
      prior <- sum(abs(total$beta[keep]) < margin, na.rm = TRUE)
      point <- sum(abs(out$modc_delta[keep]) < margin)
      old_display[[paste(group, margin)]] <- data.frame(unit, design = adjustment, margin,
          subset = group, historical = prior, corrected = point, omitted = point - prior,
          unestimable = sum(is.na(total$beta[keep])))
      result[[paste(group,margin)]] <- data.frame(unit, design = adjustment, margin, subset = group,
        n = sum(keep), point_inside = point, above = sum(keep & greater), below = sum(keep & smaller),
        inside = sum(keep & same), unresolved = sum(keep & !(same | greater | smaller)),
        unadjusted_inside = sum(keep & ci_inside), eligible_share = sum(keep & out$share_test),
        lower_share = sum(keep & out$share_lower_q < cutoff), joint = sum(keep & q$lower_share_inside < cutoff))
    }
  }
  list(effects = out, summary = bind_rows(result), display = bind_rows(old_display))
}
adult_genes <- equivalence("genes","sex_batch", gene_tests)
print(filter(adult_genes$summary, subset == "opposing_calls"))
print(filter(adult_genes$display, subset == "all"))

# 4. Retain every marginal and joint direction. A difference in raw
# proportions is descriptive. Direction of a model call uses its coefficient.
summarize_methods <- function(d, input, unit, adjustment) {
  summaries <- risks <- list()
  for (name in names(input$models)) {
    fit <- input$models[[name]]
    x <- d[match(fit$source_idx, d$source_idx), ]
    mark <- fit$mark[1]
    method <- fit$method[1]
    called <- fit$q < cutoff
    stopifnot(!anyNA(fit$beta[called]))
    groups <- list(all = rep(TRUE, nrow(fit)), clean = x$analysis, large = x$new_sites >= 1000)
    previous <- if (mark %in% c("mc","hmc")) p.adjust(x[[paste0(mark, "_p")]], "BH") < .05 else NULL
    for (group in names(groups)) {
      keep <- groups[[group]]
      if (!any(keep)) next
      effect <- fit$delta[keep]
      chosen <- called & keep
      selected <- fit$delta[chosen]
      slope <- fit$beta[chosen]
      summaries[[paste(name, group)]] <- data.frame(unit, design = adjustment, method, mark, subset = group,
        n = sum(keep), called = sum(chosen), higher = sum(slope > 0), lower = sum(slope < 0),
        mismatch_mean = sum(sign(slope) != sign(selected)), mean = mean(effect), median = median(effect),
        q10 = unname(quantile(effect, .1)), q90 = unname(quantile(effect, .9)),
        positive = sum(effect > 1e-7), negative = sum(effect < -1e-7), median_called_abs = median(abs(selected)),
        called_gt1 = sum(abs(selected) > 1), called_gt2 = sum(abs(selected) > 2),
        prior = if (is.null(previous)) NA else sum(previous & keep),
        prior_overlap = if (is.null(previous)) NA else sum(previous & chosen))
    }
    if (unit != "peaks") next
    for (target in c("K119ub_Up", "K119ub_Down")) for (s in c(1,-1)) {
      rules <- setNames(list(called & sign(fit$beta) == s), method)
      if (method == "percent") {
        rules$unthresholded <- s * fit$delta > 1e-7
        # The historical rule was applied after write.table's 15-digit
        # representation. Keep the full estimate in the model. For strict
        # comparisons this removes a false crossing at exactly -1 point
        # (see the count-level calculation at the end of this section).
        historical_delta <- as.numeric(sprintf("%.15g", fit$delta))
        rules$one_point <- s * historical_delta > 1
        rules$five_points <- s * historical_delta > 5
      }
      for (rule in names(rules)) {
        prob <- peak_risks(x, target, rules[[rule]], draws)
        risks[[length(risks) + 1L]] <- data.frame(unit, design = adjustment, method = rule,
         mark, annotation = target, direction = if (s == 1) "positive" else "negative", prob)
      }
    }
  }
  list(summary = bind_rows(summaries), risks = bind_rows(risks))
}
joint_directions <- function(data, unit, adjustment) {
  groups <- list(all = rep(TRUE, nrow(data)), clean = data$analysis)
  if (unit == "peaks") for (label in unique(data$Annotation)) groups[[label]] <- data$Annotation == label
  rows <- list()
  for (label in names(groups)) {
    x <- data[groups[[label]], ]
    for (method in c("edgeR", "percent", "asin", "fixed", "scaled")) {
      both <- x[[paste0("mc_",method,"_q")]] < .05 & x[[paste0("hmc_",method,"_q")]] < .05
      for (m in c(-1,1)) for (h in c(-1,1)) {
        match <- x$mc_delta * m > 1e-7 & x$hmc_delta * h > 1e-7
        record <- data.frame(unit, design = adjustment, subset = label, method, n = nrow(x), m, h,
                             means = sum(match), both = sum(both), both_matching = sum(match & both))
        for (measure in c("modc","share")) {
          k <- paste(measure, method, sep = "_")
          if (!paste0(k,"_q") %in% names(x)) next
          significant <- match & both & x[[paste0(k,"_q")]] < .05
          direction <- x[[paste0(k,"_sign")]]
          record[[paste0(measure,"_up")]] <- sum(significant & direction > 0, na.rm = TRUE)
          record[[paste0(measure,"_down")]] <- sum(significant & direction < 0, na.rm = TRUE)
        }
        rows[[length(rows) + 1L]] <- record
      }
    }
  }
  bind_rows(rows)
}

# 5. Without moderation each gene or peak estimates its own uncertainty
# from four residual degrees of freedom in the sex plus batch model.
unmoderated <- function(d, mask, unit) {
  design <- cbind(1, as.integer(meta$condition == "mutant"), as.integer(meta$sex == "male"),
                  as.integer(meta$batch == 2))
  y <- 100 * as.matrix(d[paste0(meta$sample_id, "_modc")]) / as.matrix(d[paste0(meta$sample_id, "_total_c")])
  inverse <- solve(crossprod(design))
  beta <- y %*% design %*% inverse
  residual <- y - beta %*% t(design)
  se <- sqrt(inverse[2,2] * rowSums(residual^2) / 4)
  estimate <- beta[,2]
  ok <- se > 1e-9
  stopifnot(max(abs(estimate - (rowMeans(y[,5:8]) - rowMeans(y[,1:4])))) < 1e-9)
  groups <- list(all = rep(TRUE,nrow(d)), opposing_calls = mask)
  rows <- list()
  for (margin in margins) {
    p <- rep(1, nrow(d))
    p[ok] <- pmax(pt((estimate[ok] + margin) / se[ok], 4, lower.tail = FALSE),
                  pt((estimate[ok] - margin) / se[ok], 4))
    adjusted <- p.adjust(p, "BH")
    for (group in names(groups)) {
      i <- groups[[group]]
      rows[[paste(group, margin)]] <- data.frame(unit, group, n = sum(i), margin,
        ineligible = sum(i & !ok), near = sum(i & abs(estimate) < margin),
        unadjusted = sum(i & p < .05), adjusted = sum(i & adjusted < .05))
    }
  }
  bind_rows(rows)
}

# 6. Generate comparable tables without combining adjustment families.
summary <- risks <- joint <- tested <- original <- uncertainty <- list()
for (unit in c("genes", "peaks")) {
  d <- read_model(file.path(inputs, paste0("adult_", unit, "_records.tsv.gz")))
  for (adjust in c("sex","sex_batch")) {
    label <- paste(unit, adjust, sep = "_")
    a <- if (label == "genes_sex_batch") gene_tests else collect_models(unit, adjust, d)
    b <- if (label == "genes_sex_batch") adult_genes else equivalence(unit, adjust, a)
    c <- summarize_methods(d, a, unit, adjust)
    summary[[label]] <- c$summary
    risks[[label]] <- c$risks
    joint[[label]] <- joint_directions(a$intervals, unit, adjust)
    tested[[label]] <- b$summary
    original[[label]] <- b$display
    if (adjust == "sex_batch") uncertainty[[label]] <- unmoderated(d, b$effects$edge_opposed, unit)
    saveRDS(a$intervals, file.path(tables, paste0(label, "_decisions.rds")))
    write_precise(b$effects, file.path(tables, paste0(label, "_equivalence.tsv.gz")))
    cat(label, "finished\n")
  }
}
write_precise(bind_rows(summary), file.path(tables, "models.tsv"))
write_precise(bind_rows(risks), file.path(tables, "enrichment.tsv"))
write_precise(bind_rows(joint), file.path(tables, "joint.tsv"))
write_precise(bind_rows(tested), file.path(tables, "equivalence.tsv"))
write_precise(bind_rows(uncertainty), file.path(tables, "unmoderated.tsv"))
write_precise(bind_rows(original), file.path(historical, "omitted_estimates.tsv"))
cat("Saved membership, model and margin comparisons in", tables, "\n")

# 7. Why does the printed precision matter for one threshold? Search all
# percent fits rather than assuming which peak is responsible. A single
# unmodified call in one of four mutant pools with 25 measured reads gives
# an exact change of -100/(4*25), equal to -1 percentage point.
boundary_records <- list()
for (design in c("sex","sex_batch")) {
  model <- read_model(file.path(historical, paste0("peaks_", design, "_models.tsv.gz"))) %>% filter(method == "percent")
  rounded <- as.numeric(sprintf("%.15g", model$delta))
  changed <- (abs(model$delta) > 1) != (abs(rounded) > 1) | (abs(model$delta) > 5) != (abs(rounded) > 5)
  boundary_records[[design]] <- data.frame(design, model[changed, c("source_idx","mark","delta")],
                                           historical = rounded[changed])
}
edge <- bind_rows(boundary_records)
peaks <- read_model(file.path(inputs, "adult_peaks_records.tsv.gz"))
for (i in seq_len(nrow(edge))) {
  row <- peaks[match(edge$source_idx[i], peaks$source_idx), ]
  count <- function(name) as.numeric(row[paste0(meta$sample_id, "_", name)])
  measured <- count("total_c")
  numerator <- if (edge$mark[i] == "typed") count("mc") + count("hmc") else count(edge$mark[i])
  deficit <- measured - numerator
  only <- which(deficit != 0)
  stopifnot(length(only) == 1L, only > 4L)
  edge$exact_pp[i] <- -100 * deficit[only] / (4 * measured[only])
  edge$region[i] <- row$name
  edge$event_before[i] <- as.integer(abs(edge$delta[i]) > 1)
  edge$event_exact[i] <- as.integer(abs(edge$exact_pp[i]) > 1)
}
stopifnot(all(edge$exact_pp == edge$historical))
print(edge)
write_precise(edge, file.path(historical, "strict_threshold.tsv"))
