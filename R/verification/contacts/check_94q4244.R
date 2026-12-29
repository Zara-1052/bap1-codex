# Rscript verification/contacts/check_94q4244.R
# Reconstruct the 12:25 and 13:07 source tables at the two exact commits.
# Counts, identities, signs, eligibility and printed displays are exact.
# Use 1e-10 for regrouping full-precision sums, means, rank correlations
# and standard errors. A 1e-7 bound covers independent power inversion.
source("verification/contacts/compare.R")
source("94_claims/archive.R")
current <- function(sheet) fread(file.path("94_claims/tables/first",paste0(sheet,".tsv")))
initial <- function(file,version = "271bc46") {
   path <- file.path("investigations/ub_composition",paste0(file,".tsv"))
   as.data.table(archive_table(version,path))
}
archived <- function(path) as.data.table(archive_table("271bc46",paste0(path,".tsv")))
checks <- list()
dates <- initial("results/date_effects")[mark == "H2AK119ubLate"]
plots <- initial("results/lab_scale_effects")[class != "readable"]
observed <- current("class_dates")
depth <- melt(dates, id.vars = "date", measure.vars = unique(observed$class),
              variable.name = "class", value.name = "depth", variable.factor = FALSE)
aligned <- merge(depth, plots, by = c("date","class"))
checks$classes <- check_columns(observed, aligned, "earlier date responses", c("class","date"), tolerance = 1e-10)
full <- aligned[, .(dates = .N, depth_mean = mean(depth), depth_min = min(depth), depth_max = max(depth),
         negative = sum(depth < 0), positive = sum(depth > 0), lab = mean(lab_scale),
         multiplier = mean(lab_scale) / mean(depth), sign_change = sign(mean(lab_scale)) != sign(mean(depth))), by=class]
checks$summaries <- check_columns(current("class_summary"),full,"dated class means","class",
     tolerance = 1e-10, exact = c("dates","negative","positive","sign_change"))
d <- with(dates, me3_only - quiet)
ci <- t.test(d)$conf.int
checks$CI <- check_columns(current("domain_interval"),
    data.table(estimate = mean(d),n = length(d),low = ci[1],high = ci[2]),"date interval",
    tolerance = 1e-10, exact = "n")
pooled <- initial("results/lab_scale_other_marks")
paired <- initial("results/p99_other_marks_offsets")[, .(paired = mean(offset),low = min(offset),high = max(offset),
             dates = .N, negative_dates = sum(offset < 0)),by = mark]
original <- merge(pooled,paired,by="mark")
original[, displayed_difference := lab_scale_pooled - share_scale_pooled]
numbers <- current("other_offsets")
numbers[, `:=`(lab_scale_pooled = round(lab_scale_pooled,3), share_scale_pooled = round(share_scale_pooled,3))]
checks$other <- check_columns(numbers,original,"other assay scales",c("mark","class"),
       tolerance = 1e-10, exact = c("n_ctrl","n_mut","dates","negative_dates","lab_scale_pooled","share_scale_pooled"))
ranked <- archived("investigations/temporal_order/results/level_strata")[
        stratifier == "ctrl_ac_level", .(ub = mean(ub_eff_heldout), ac = mean(ac_eff)), by=.(decile=q+1)]
ranked[, version := "all acetylation controls"]
panel <- initial("results/figure_panelD")[, .(version = "panel D", decile = q + 1L, ub, ac)]
others <- archived("reviews/opus_redteam/results/claim2_decile_effects")[
    startsWith(table,"H2AK119ubLate by control ac_"), .(version = fifelse(grepl("density",table), "pooled CPM per kb",
                     "pooled CPM"), decile, ub = body_all, ac = NA_real_)]
checks$activity <- check_columns(current("activity_deciles"), rbind(ranked,panel,others,use.names=TRUE),
       "four decile estimates", c("version","decile"), tolerance = 1e-10)
models <- initial("results/map_intergenic_rna")[model == "full"]
checks$slopes <- check_columns(current("map_formulas")[model == "region"],models[, .(map,n,estimate = coef,se)],
  "earlier formula excluding the gene term","map",tolerance = 1e-10, exact = "n")
pc <- initial("results/map_pc1")
pc[, `:=`(rank_compensated = rank(adult_change),rank_map = rank(ub_map)), by = q]
B <- pc[q %in% 0:1, .(n = .N, rho = cor(rank_map,rank_compensated)), by = q]
checks$ranks <- check_columns(current("PC1_ranks"),pc,"reported quintiles and ranks", c("chrom","mb"),
                              fields = c("q","rank_compensated","rank_map"))
checks$B <- check_columns(current("B_change"), B, "first two compartment strata","q", tolerance = 1e-10, exact = "n")
gc <- initial("results/map_gc")
fit <- lm(ub_map ~ gc + lab_readable + lower_frac, data = na.omit(gc))
checks$gc <- check_columns(current("sequence_model"),data.table(rank = fit$rank,R2=summary(fit)$r.squared),
          "map with three covariates", tolerance = 1e-10, exact = "rank")
clusters <- initial("specific/results/hox_by_date")[region == "me3_peak_bins"]
checks$hox <- check_columns(current("Hox_all_dates"), clusters, "Hox all contrasts", c("cluster","date"),
   names(current("Hox_all_dates")), tolerance = 1e-10, exact = c("mut_count","ctrl_count"))

# Exclusions and the older versus revised fragment summaries.
circular <- archived("reviews/opus_redteam/results/claim1_implied_offsets")
lab <- archived("reviews/opus_redteam/results/claim1_gate_offsets")[statistic == "log2 total (lab offset)",offset_mean]
support <- circular[statistic == "all_q0.99", offset_mean]
limits <- circular[statistic %in% c("outside_up_q0.99","outside_up_and_active_q0.99"),
            .(statistic, offset_mean, versus_lab = 100 - 100*offset_mean/lab,
              versus_support = 100 - 100*offset_mean/support)]
checks$exclusion <- check_columns(current("called_exclusion"), limits, "post-selection offsets","statistic",tolerance = 1e-10)
band <- initial("specific/results/summary/band_summary")[
  subset == "me3_no_active" & tmin == 10 & cre == "cre_excluded" & band == "primary" &
    direction == "loss" & ref %in% c("q01","q0","local250")]
first <- current("fragment_excess")[version == "earlier"]
checks$band <- check_columns(first[,.(ref,n_peaks, ctrl_frag_frac = round(domain/100,4),
   null_ctrl_frag_frac = round(matched/100,4),net_ctrl_frag_frac = round(excess_pp/100,4))],
   band,"fragment mass beyond the quiet reference", "ref",
   c("n_peaks","ctrl_frag_frac","null_ctrl_frag_frac","net_ctrl_frag_frac"))
late <- rbindlist(list(filters=initial("sensitivity/results/filters_summary"),
  flank=initial("sensitivity/results/flank_summary"), remap=initial("sensitivity/results/fullmm10_summary")),idcol="test")
checks$filters <- check_columns(current("domain_sensitivity"),late[group == "me3_only_minus_quiet"],
       "three sensitivity families", c("test","setting"),tolerance = 1e-10, exact = c("n_dates","n_dates_negative"))
checks$geometry <- check_columns(current("region_geometry"),initial("verify/comparison_date_effects")[variant == "exact"],
       "blind date comparisons","group", tolerance = 1e-10)
dose <- initial("spike/results/expansion/per_library_log2")[mark == "H2AK119ub"]
times <- initial("spike/results/expansion/date_differences")[mark == "H2AK119ub"]
checks$time <- check_columns(current("spike_dates"),
  times[, .(collection_date, difference = diff_log2_mut_minus_ctrl)],"mouse to E. coli","collection_date", tolerance=1e-10)
dose[, abundance := ecoli_pairs_masked/mouse_pairs_est]
by_time <- dose[, .(center = exp(mean(log(abundance)))), by=collection_date]
tt <- t.test(times$diff_log2_mut_minus_ctrl)
checks$span <- check_columns(current("spike_span"),
  data.table(library_fold = max(dose$abundance) / min(dose$abundance),
             date_fold = max(by_time$center) / min(by_time$center),
             lower = tt$conf.int[1], upper = tt$conf.int[2]),"dose and interval", tolerance=1e-10)
counts <- initial("spike/results/expansion/species_counts_primary")[species == "P1_cre"]
phenotype <- initial("spike/results/expansion/ctrl3_phenotype_from_primary_shares")
joint <- merge(counts,phenotype,by.x="library",by.y="public_name",all.y = TRUE)
# The sparse species table omitted P1_cre entirely for control 2.
# The control appears among the E. coli counts, so its absent count is zero.
all_counts <- initial("spike/results/expansion/species_counts_primary")
stopifnot(all(joint$library %in% all_counts[species == "ecoli",library]))
joint[is.na(pairs), pairs := 0]
joint[, group := ifelse(library == "H2AK119ubLateCtrl3","Ctrl3",genotype)]
checks$control <- check_columns(current("Ctrl3_marker")[basis == "historical"],
    joint[, .(libraries = .N, cre_low = min(pairs),cre_high = max(pairs),gain_low = min(s_ov_up),
            gain_high = max(s_ov_up)),by=group],"Ctrl3 transgene and phenotype","group",
   tolerance = 1e-10, exact = c("cre_low","cre_high","libraries"))

# Independent per-library ratios on the archived mismatch counts.
inputs <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"scratch/opus/redteam/mism")
files <- list.files(inputs, "[.]tsv$",full.names=TRUE)
if (length(files)) {
  read_ratios <- function(file) {
     x <- fread(file)[chrom != "chrX"]
     rate <- sum(x$mism)/sum(x$bases)
     group <- x[chrom == "chr8" & mb >= 30 & mb < 43]
     data.table(lib = sub(".tsv$","",basename(file)), pooled_chr8_30_43 = sum(group$mism) / (rate * sum(group$bases)),
       median_chr8_30_43 = group[bases >= 20000,median((mism+.5)/(bases*rate+.5))])
  }
  ratios <- rbindlist(lapply(files,read_ratios))
  write_precise(ratios,"verification/contacts/94q43_mismatch.tsv")
} else {
  cat("Testing stored reductions. Earlier mismatch counts are unavailable.\n")
  ratios <- fread("verification/contacts/94q43_mismatch.tsv")
}
checks$library <- check_columns(current("mismatch_libraries"),ratios,"early chr8 comparison","lib",tolerance=1e-10)
stopifnot(setequal(current("mismatch_libraries")[high_pool == FALSE,lib],
    c("H2AK119ubLateCtrl5","H2AK119ubLateCtrl6","H3K27me1LateCtrl3")))

# Exact earlier share tables as seen by the second reader.
reported <- initial("other_assays/results/share_change_pp","31b01a2")[assay == "H2AK119ub_adult_reference"]
dilution <- initial("other_assays/results/dilution_check","31b01a2")
matched <- current("dilution_support")
for (field in c("ctrl_mean_share_pct","mut_mean_share_pct","change_pct_points","lambda",
                     "expected_R_dilution","observed_mean_R"))
    set(matched,j=field,value=signif(matched[[field]],4))
checks$shares <- check_columns(matched,reported[class %in% matched$class],"quiet share and alternatives","class",
                   c("ctrl_mean_share_pct","mut_mean_share_pct","change_pct_points"))
checks$dilution <- check_columns(matched[class != "active"],dilution,"dilution as a restatement","class")
multiples <- current("relative_losses")
checks$multiple <- check_columns(multiples,full[class %in% multiples$class,
             .(class,ratio=multiplier,depth_mean,lab)],"early class loss ratios","class",tolerance = 1e-10)
# A distinct solver for the proposal, independent of power.t.test().
design <- current("power_scenarios")
sample_size <- function(change) {
   d <- change / .1
   normal <- 2 * 2.8^2 / d^2
   power <- function(n) {
     df <- 2*n - 2
     shift <- d * sqrt(n/2)
     cutoff <- qt(.975, df)
     pt(-cutoff,df,shift) + pt(cutoff,df,shift,lower.tail = FALSE)
   }
   n <- uniroot(function(s) power(s) - .8, c(2,1000),tol=1e-11)$root
   data.table(change,approximate=normal,n_normal=ceiling(normal),exact=n,
              per_genotype=ceiling(n),power_at_three=power(3))
}
checks$power <- check_columns(design,rbindlist(lapply(c(.12,.15,.17),sample_size)), "assumed assay precision",
    "change", tolerance = 1e-7, exact = c("n_normal","per_genotype"))
stopifnot(identical(round(range(current("detectable_change")$approximate_percent)),c(27,49)))
write_comparisons(checks,"94q4244.tsv")
