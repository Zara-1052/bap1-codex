# 22_ubiquitin/section_22t_first_matching.R
# How much did the distance cut at 50 kb obscure about the quiet comparator?
# Historical analysis. Use 22k and 22l for the later distance definitions.
# Unit: a change in the share of one library, paired by collection date.
# Inputs: 22s counts and territories, 22d library key, 22j–l summaries.
# Outputs: tables/historical/nine_bands/ class and RNA matches, distance
# profiles, reference comparisons and the direct changes after subdivision.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22t_first_matching.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/composition_sensitivity.R")
root <- "22_ubiquitin/tables"
out <- file.path(root,"historical/nine_bands")
current <- file.path(root,"sensitivity")
meta <- fread(file.path(root,"library_key.tsv"),colClasses=list(character="date"))[
  stage=="adult" & mark=="ub",.(srr,date,genotype)]
distance_levels <- c("in_peak","0-0.5kb","0.5-1kb","1-2kb","2-5kb","5-10kb",
                     "10-20kb","20-50kb",">50kb")

# 22t.1  Keep the same fragments and library depths ----
# The earlier index used 8 classes, 4 overlay flags and 9 distances.
# The 288 and 1,728 strides recover the two RNA tiers from that index.
decode_nine <- function(x) {
  x[,lab:=code%%8L]
  x[,ovl:=(code%/%8L)%%4L]
  x[,dac:=(code%/%32L)%%9L]
  x[,tierN:=(code%/%288L)%%6L]
  x[,tierT:=(code%/%1728L)%%6L]
  x[,genic:=as.integer(tierN>0L)]
  x[]
}
counts <- decode_nine(fread(file.path(out,"variant_counts.tsv.gz"))[
  scheme=="main" & mapping=="lab" & variant=="q30_dedup"])
area <- decode_nine(fread(file.path(out,"territory.tsv")))
setnames(area,"bins","count")
library_totals <- class_shares(counts)
depth <- library_totals$depth
ids <- names(depth)
stopifnot(setequal(ids,meta$srr),!anyDuplicated(meta$srr))
n_readable <- area[lab!=7L,sum(count)]
domain <- function(x) x$lab==6L
quiet <- function(x) x$lab %in% 0:1
genic_quiet <- function(x) x$lab==1L

# 22t.2  Reweight quiet bins to the domain distance distribution ----
# In every distance band with both classes, multiply quiet counts by
# domain bins / quiet bins. Compare them with domain counts confined
# to the same bands. Keep a record of unsupported reference territory.
matched <- standardize_territory(counts,area,quiet,domain,"dac")
print(matched$weights)
print(matched$counts[srr=="SRR37101563"])
matched_genic <- standardize_territory(counts,area,quiet,domain,c("dac","genic"))
effects <- notes <- weights <- list()
for (tag in c("dac","dacxgenic")) {
  fit <- if (tag=="dac") matched else matched_genic
  pairs <- fit$counts[match(ids,fit$counts$srr)]
  stopifnot(identical(pairs$srr,ids))
  measured <- library_totals$shares
  shares <- cbind(me3_only=measured[,"me3_only"],me3_only_common_strata=pairs$observed/depth,
                  quiet_unmatched=measured[,"quiet"],weighted=pairs$expected/depth)
  target <- paste0("quiet_std_to_me3_",tag)
  colnames(shares)[4L] <- target
  changes <- date_shifts(shares,meta)
  changes[,(paste0("me3_only_minus_quiet_std_",tag)):=me3_only_common_strata-get(target)]
  changes[,me3_only_minus_quiet_unmatched:=me3_only-quiet_unmatched]
  name <- paste0("me3_vs_quiet_matched_",tag)
  effects[[name]] <- long_shifts(changes,name)
  notes[[name]] <- data.table(comparison=name,me3_territory_without_quiet_stratum=fit$missing)
  weights[[name]] <- cbind(comparison=name,fit$weights)
}

# 22t.3  Could distance also account for the expression gradient? ----
# Here the target is all quiet genic territory. Keep unmatched symbols
# and genes outside the RNA model in separate strata. A zero count in
# the by-class matching table has no finite log share.
classes <- list(me3_only=domain,quiet=quiet,quiet_inter=function(x)x$lab==0L,
                quiet_genic=genic_quiet,bivalent=function(x)x$lab==5L,
                ub_other=function(x)x$lab==3L,flank=function(x)x$lab==2L)
for (label in names(classes)) {
  values <- by_distance(counts[classes[[label]](counts)],depth)
  name <- paste0("by_distance_",label)
  effects[[name]] <- long_shifts(date_shifts(values,meta),name)
}
tiers <- c("unmatched","filtered","T1_low","T2_mid","T3_top")
for (ranking in c("tierN","tierT")) {
  scaled <- matrix(NA_real_,length(ids),5L,dimnames=list(ids,paste0("quiet_genic_",tiers,"_std")))
  for (level in seq_along(tiers)) {
    subset_tier <- function(x) x$lab==1L & x[[ranking]]==level
    fit <- standardize_territory(counts,area,subset_tier,genic_quiet,"dac")
    scaled[,level] <- fit$counts$expected[match(ids,fit$counts$srr)]/depth
    name <- paste0(ranking,"_",tiers[level],"_std_to_quiet_genic_dac")
    notes[[name]] <- data.table(comparison=name,reference_territory_without_source_stratum=fit$missing)
    weights[[name]] <- cbind(comparison=name,fit$weights)
    if (level>1L) {
      name <- paste0("by_distance_quiet_genic_",ranking,"_",tiers[level])
      shares <- by_distance(counts[subset_tier(counts)],depth)
      effects[[name]] <- long_shifts(date_shifts(shares,meta),name)
    }
  }
  shifts <- date_shifts(scaled,meta)
  shifts[,T3_minus_T1_std:=quiet_genic_T3_top_std-quiet_genic_T1_low_std]
  shifts[,filtered_minus_T3_std:=quiet_genic_filtered_std-quiet_genic_T3_top_std]
  name <- paste0("expression_std_dac_",ranking)
  effects[[name]] <- long_shifts(shifts,name)
}
dates <- rbindlist(effects)
summary <- across_dates(dates)
write_precise(dates,file.path(out,"matched_date_effects.tsv"))
write_precise(summary,file.path(out,"matched_summary.tsv"))
write_precise(rbindlist(notes,fill=TRUE),file.path(out,"matched_notes.tsv"))
write_precise(rbindlist(weights,fill=TRUE),file.path(out,"matched_weights.tsv"))
labels <- list(me3_only=domain,quiet=quiet,quiet_genic=genic_quiet,
               quiet_genic_T3_top=function(x) x$lab==1L & x$tierN==5L,
               quiet_genic_T1_low=function(x) x$lab==1L & x$tierN==3L,
               quiet_genic_filtered=function(x) x$lab==1L & x$tierN==2L)
support <- rbindlist(lapply(names(labels),function(label) {
  selected <- area[labels[[label]](area)]
  bp <- vapply(0:8,function(i) sum(selected$count[selected$dac==i])*50,0)
  data.table(class=label,distance=distance_levels,bp=bp,fraction_of_class=bp/sum(bp))
}))
print(support[distance==">50kb"])
write_precise(support,file.path(out,"matched_territory_by_distance.tsv"))

# 22t.4  Recover the original three distance profiles ----
# The third profile excludes control H3K27me3 and DiffBind gains and
# losses. It can still include active bins, flanks and invariant calls.
# Preserve zeros here. The later profile treats a zero share as missing.
exclusions <- list(all_readable=function(x)x$lab!=7L,
                   excl_ctrl_me3=function(x)!x$lab %in% 5:7,
                   excl_ctrl_me3_and_diffbind_ub=function(x)!x$lab %in% 5:7 & !x$ovl %in% 1:2)
locations <- list(intergenic=function(x)x$tierN==0L,genic=function(x)x$tierN>0L,
                  genic_T3_top=function(x)x$tierN==5L,genic_other=function(x)x$tierN %in% 1:4)
profiles <- enrichment <- library_shares <- list()
for (selection in names(exclusions)) {
  for (location in names(locations)) {
    include <- function(x) exclusions[[selection]](x) & locations[[location]](x)
    reads <- counts[include(counts)]
    ref <- area[include(area)]
    values <- count_matrix(reads,distance_levels[reads$dac+1L],distance_levels,ids)/depth
    name <- paste(selection,location)
    library_shares[[name]] <- cbind(exclusion=selection,gene_set=location,srr=ids,as.data.table(values))
    shifts <- long_shifts(date_shifts(values,meta),location)
    shifts[,exclusion:=selection]
    setnames(shifts,c("setting","group"),c("gene_set","distance"))
    profiles[[name]] <- shifts
    territory <- vapply(0:8,function(i)sum(ref$count[ref$dac==i]),0)
    relative <- sweep(values,2L,territory/n_readable,"/")
    libraries <- cbind(meta[match(ids,meta$srr)],as.data.table(relative))
    geometric <- libraries[,lapply(.SD,function(x)exp(mean(log(x),na.rm=TRUE))),
                           by=.(date,genotype),.SDcols=distance_levels]
    ratio <- melt(geometric,id.vars=c("date","genotype"),variable.factor=FALSE,
                  variable.name="distance",value.name="enrichment_vs_readable_mean")
    ratio[,exclusion:=selection]
    ratio[,gene_set:=location]
    ratio[,territory_bp:=50*territory[match(distance,distance_levels)]]
    enrichment[[name]] <- ratio
  }
}
profile_dates <- rbindlist(profiles)
profile_summary <- across_dates(profile_dates,c("exclusion","gene_set","distance"))
write_precise(rbindlist(library_shares),file.path(out,"distance_library_shares.tsv"))
write_precise(profile_dates,file.path(out,"distance_date_effects.tsv"))
write_precise(profile_summary,file.path(out,"distance_summary.tsv"))
write_precise(rbindlist(enrichment),file.path(out,"distance_enrichment_by_genotype.tsv"))

# 22t.5  Which contrasts change when the last band is split in four? ----
# Compare the same dates, reference classes and standardization targets.
# A shift from one band to four redistributes weights among remote bins.
keys <- c("setting","date","group")
later <- fread(file.path(current,"matched_date_effects.tsv"),colClasses=list(character="date"))
paired <- merge(dates[!startsWith(setting,"by_distance_")],later,by=keys,
                suffixes=c("_nine","_twelve"),all.x=TRUE)
stopifnot(!anyNA(paired$n_ctrl_twelve),all(paired$n_ctrl_nine==paired$n_ctrl_twelve),
          all(paired$n_mut_nine==paired$n_mut_twelve),!anyDuplicated(paired,by=keys))
paired[,change:=log2_mut_ctrl_twelve-log2_mut_ctrl_nine]
paired[,sign_change:=sign(log2_mut_ctrl_twelve)!=sign(log2_mut_ctrl_nine)]
comparison <- paired[,.(mean_nine=mean(log2_mut_ctrl_nine),mean_twelve=mean(log2_mut_ctrl_twelve),
                       change=mean(change),date_sign_changes=sum(sign_change)),by=.(setting,group)]
print(comparison[grepl("minus_.*std",group)])
write_precise(paired,file.path(out,"distance_changes_by_date.tsv"))
write_precise(comparison,file.path(out,"distance_changes.tsv"))

# The original paired-reference analysis used MAPQ ≥30 only. These
# unchanged estimates do not use the distance stratum. Keep their own keys.
for (file in c("fullmm10_date_effects.tsv","fullmm10_summary.tsv")) {
  tab <- fread(file.path(current,file))[!startsWith(setting,"q1__")]
  write_precise(tab,file.path(out,file))
}
split <- fread(file.path(current,"fullmm10_library_shares_split.tsv"))[variant=="q30_dedup",!"variant"]
write_precise(split,file.path(out,"fullmm10_library_shares_split.tsv"))
cat(nrow(profile_dates),"date and distance comparisons and",nrow(dates),"matching estimates saved in",out,"\n")
