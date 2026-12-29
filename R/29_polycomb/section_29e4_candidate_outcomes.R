# 29_polycomb/section_29e4_candidate_outcomes.R
# How does the H3K27me3 response differ between matched high and low candidate groups?
# Unit    an upper-versus-lower weighted signal per library, then a paired mutant-minus-control change
# Inputs  29e3 assignments and weights, 03b individual signals, 29b3 flanks and 29b5 control alternatives
# Outputs 29_polycomb/tables/matching/ forecast ratios, per-library measurements and genomic intervals
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29e4_candidate_outcomes.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/matched_signals.R")
out <- match_root
forward_bounds <- Sys.getenv("BAP1_QUARTILE_SCALE","source")=="source"
if (!forward_bounds) {
  out <- file.path(out,"double_bounds")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
}
subgroup <- match.arg(Sys.getenv("BAP1_POLYCOMB_SUBGROUP","main"),c("main","distal","promoter","aclost","external"))
if (subgroup!="main") out <- file.path(out,"additional",subgroup)
versions <- c("exchange_rescaled","exclude_rescaled")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
sites <- matching_population("all",subgroup)
panels <- me3_library_signals(sites)
calibration <- alternate_controls()

# 29e4.1  Compare one pair of weighted mean signals per library ----
# Log2(upper/lower) cancels a per-library multiplier. Matching used
# signal after a per-site log transform, so this ratio answers a
# different question. The four pair differences give a paired t interval.
print(head(panels$local))
example <- readRDS(file.path(out,paste0("forecast_training_",subgroup,"_weights.rds")))[[1L]]
if (example$score[1L]=="e_me3_d") {
  m <- panels$local[example$landmark,,drop=FALSE]
  high <- as.vector(crossprod(example$w_high,m))
  low <- as.vector(crossprod(example$w_low,m))
  print(data.table(track=colnames(m),high,low,relative=log2(high/low)))
  print(pair_effects(high,low))
}

# 29e4.2  Carry each comparison to five windows and a double ratio ----
# Fixed-weight resampling on chromosomes is a separate uncertainty
# calculation from the four library pairs. The original forward tests
# used 1,200 draws, fewer than in the response-selected comparisons.
candidate_outcomes <- function(w,d) {
  chosen <- d[match(w$landmark,landmark)]
  stopifnot(identical(chosen$landmark,w$landmark),all(chosen[[w$score[1L]]]==w$source))
  measured <- me3_readouts(panels,w$landmark,w$w_high,w$w_low)
  measured$effects <- weighted_site_effects(chosen,w$w_high,w$w_low,1200L,c(outcome_fields,versions))
  lapply(measured,function(x) x[,c("score","mode"):=list(w$score[1L],w$mode[1L])])
}
for (scope in c("training","holdout","all")) {
  d <- with_alternative_controls(matching_population(scope,subgroup),calibration)
  prefix <- file.path(out,paste0("forecast_",scope,"_",subgroup,"_"))
  weights <- readRDS(paste0(prefix,"weights.rds"))
  pieces <- parallel::mclapply(weights,candidate_outcomes,d=d,mc.cores=workers,mc.preschedule=TRUE)
  bad <- which(!vapply(pieces,is.list,TRUE))
  if (length(bad)) stop("Comparison ",bad[1]," ",pieces[[bad[1]]])
  ratios <- rbindlist(lapply(pieces,"[[","ratios"))
  samples <- rbindlist(lapply(pieces,"[[","samples"))
  effects <- rbindlist(lapply(pieces,"[[","effects"))
  print(ratios[window=="local" & mode=="loc",.(score,ratioD,ratio_low,ratio_high,positive)])
  write_precise(ratios,paste0(prefix,"ratios.tsv"))
  write_precise(samples,paste0(prefix,"samples.tsv"))
  write_precise(effects[feature %in% outcome_fields],paste0(prefix,"effects.tsv"))
  write_precise(effects[feature %in% versions],paste0(prefix,"recalibrated.tsv"))
}
cat("Saved estimated effects and library-pair contrasts in",out,"\n")
