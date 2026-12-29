# 22_ubiquitin/section_22l_matching.R
# How different are Polycomb domains and quiet chromatin at comparable
# distances from active elements, and how much of each class is matched?
# Unit: a class-specific fragment count per date, rescaled to a reference
# distribution of genomic territory, with unmatched classes recorded.
# Inputs: 22j variant counts, 22b annotation codes and 22d sample key.
# Outputs: tables/sensitivity/matched_*.tsv.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22l_matching.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/composition_sensitivity.R")
out <- overlay_root
dir <- file.path(out,"sensitivity")
meta <- fread("22_ubiquitin/tables/library_key.tsv",colClasses=list(character="date"))[
             stage=="adult" & mark=="ub",.(srr,date,genotype)]
measure <- decode_counts(fread(file.path(dir,"variant_counts.tsv.gz"))[
                        scheme=="main" & mapping=="lab" & variant=="q30_dedup"])
territory <- decode_counts(fread(file.path(out,"variant_territory.tsv"))[scheme=="main"])
setnames(territory,"bins","count")
for (x in list(measure,territory)) x[,genic:=as.integer(tierN>0L)]
depth <- class_shares(measure)$depth
ids <- names(depth)

# 22l.1  Standardize quiet counts to the distance distribution of domains ----
# The expected count in each supported stratum is the quiet count times
# domain bins divided by quiet bins. The denominator remains the library's
# total readable depth. Include the unweighted comparison on all bins too.
domain <- function(x)x$lab==6L
quiet <- function(x)x$lab %in% 0:1
genic <- function(x)x$lab==1L
groups <- list(me3_only=domain,quiet=quiet,quiet_inter=function(x)x$lab==0L,
               quiet_genic=genic,bivalent=function(x)x$lab==5L,ub_other=function(x)x$lab==3L,
               flank=function(x)x$lab==2L)
records <- notes <- weights <- list()
for (keys in list("dac",c("dac","genic"))) {
  tag <- paste(keys,collapse="x")
  adjusted <- standardize_territory(measure,territory,quiet,domain,keys)
  key <- paste0("me3_vs_quiet_matched_",tag)
  matched <- adjusted$counts[match(ids,adjusted$counts$srr)]
  reference <- class_shares(measure)$shares
  shares <- cbind(me3_only=reference[,"me3_only"],me3_only_common_strata=matched$observed/depth,
                  quiet_unmatched=reference[,"quiet"],weighted=matched$expected/depth)
  label <- paste0("quiet_std_to_me3_",tag)
  colnames(shares)[4] <- label
  rownames(shares) <- ids
  shifts <- date_shifts(shares,meta)
  shifts[, (paste0("me3_only_minus_quiet_std_",tag)) := me3_only_common_strata-get(label)]
  shifts[, me3_only_minus_quiet_unmatched:=me3_only-quiet_unmatched]
  records[[key]] <- long_shifts(shifts,key)
  notes[[key]] <- data.table(comparison=key,me3_territory_without_quiet_stratum=adjusted$missing)
  weights[[key]] <- cbind(comparison=key,adjusted$weights)
  print(shifts)
}

# 22l.2  Inspect each distance band before averaging ----
# Report an undefined contrast when the class has no readable observations.
by_class <- list()
for (label in names(groups)) {
  keep <- groups[[label]](measure)
  by_class[[label]] <- date_shifts(by_distance(measure[keep],depth),meta)
  key <- paste0("by_distance_",label)
  records[[key]] <- long_shifts(by_class[[label]],key)
}
difference <- copy(by_class$me3_only)
stopifnot(identical(difference$date,by_class$quiet$date))
for (field in distance_levels)
  set(difference,j=field,value=difference[[field]]-by_class$quiet[[field]])
difference[,c("n_ctrl","n_mut"):=list(NA_integer_,NA_integer_)]
records$by_distance_me3_only_minus_quiet <- long_shifts(difference,"by_distance_me3_only_minus_quiet")

# 22l.3  Standardize expression tiers to all quiet gene territory ----
# Use both normalized counts and TPM rankings. Preserve the fraction of
# reference bins outside the support of each source population.
tiers <- c("unmatched","filtered","T1_low","T2_mid","T3_top")
for (rank in c("tierN","tierT")) {
  standardized <- matrix(NA_real_,length(depth),5L,dimnames=list(ids,paste0("quiet_genic_",tiers,"_std")))
  for (i in seq_along(tiers)) {
    in_tier <- function(x)x$lab==1L & x[[rank]]==i
    result <- standardize_territory(measure,territory,in_tier,genic,"dac")
    standardized[,i] <- result$counts$expected[match(ids,result$counts$srr)] / depth
    name <- paste0(rank,"_",tiers[i],"_std_to_quiet_genic_dac")
    notes[[name]] <- data.table(comparison=name,reference_territory_without_source_stratum=result$missing)
    weights[[name]] <- cbind(comparison=name,result$weights)
    if (i>1L) {
      key <- paste0("by_distance_quiet_genic_",rank,"_",tiers[i])
      scores <- date_shifts(by_distance(measure[in_tier(measure)],depth),meta)
      records[[key]] <- long_shifts(scores,key)
    }
  }
  shifts <- date_shifts(standardized,meta)
  shifts[,T3_minus_T1_std:=quiet_genic_T3_top_std-quiet_genic_T1_low_std]
  shifts[,filtered_minus_T3_std:=quiet_genic_filtered_std-quiet_genic_T3_top_std]
  key <- paste0("expression_std_dac_",rank)
  records[[key]] <- long_shifts(shifts,key)
}
dates <- rbindlist(records,fill=TRUE)
summary <- across_dates(dates)
print(summary[setting=="by_distance_me3_only_minus_quiet" & n_dates>0])
write_precise(dates,file.path(dir,"matched_date_effects.tsv"))
write_precise(summary,file.path(dir,"matched_summary.tsv"))
write_precise(rbindlist(notes,fill=TRUE),file.path(dir,"matched_notes.tsv"))
write_precise(rbindlist(weights,fill=TRUE),file.path(dir,"matched_weights.tsv"))

# 22l.4  Show the territory actually represented in the strata ----
supported <- list(me3_only=domain,quiet=quiet,quiet_genic=genic,
                  quiet_genic_T3_top=function(x)genic(x)&x$tierN==5L,
                  quiet_genic_T1_low=function(x)genic(x)&x$tierN==3L,
                  quiet_genic_filtered=function(x)genic(x)&x$tierN==2L)
areas <- rbindlist(lapply(names(supported),function(label) {
  x <- territory[supported[[label]](territory)]
  bp <- vapply(0:11,function(i)sum(as.numeric(x$count[x$dac==i]))*50,numeric(1))
  data.table(class=label,distance=distance_levels,bp=bp,fraction_of_class=bp/sum(bp))
}))
write_precise(areas,file.path(dir,"matched_territory_by_distance.tsv"))
cat("Saved standardized, unweighted and support tables in",dir,"\n")
