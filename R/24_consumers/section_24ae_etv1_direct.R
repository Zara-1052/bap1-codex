# 24_consumers/section_24ae_etv1_direct.R
# Can direct BigWig measurements reproduce the two ETV1 comparisons?
# Unit is a retained published interval or one library mean across intervals.
# Inputs are 37k loci, original BigWigs, 24ac native totals and 24q chromosome sizes.
# Outputs are tables/v2_q1_*.tsv, v6_q1_p12ub.tsv, q1_direct.tsv.gz,
# q1_native_totals.tsv and sensitivity to the rounded factor.
# Working directory is research/R
# Rscript 24_consumers/section_24ae_etv1_direct.R

library(data.table)
setDTthreads(1L)
source("24_consumers/interval_signals.R")
source("37_nuclear/assay_design.R")
source("24_offsets/height_distributions.R")
out <- "24_consumers/tables"
nuclear <- "37_nuclear/tables"
regions <- fread(file.path(nuclear,"etv_ac_loci.tsv.gz"))[clean==TRUE & autosomal==TRUE]
catalog <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv",colClasses="character")
direct <- fread(file.path(out,"v1_totals.tsv"))
factors <- fread(file.path(out,"v1_factors.tsv"))
sizes <- fread("24_offsets/tables/mask_counts.tsv")[chrom!="chrX"]
selected <- catalog[role=="primary" & ((stage=="adult" & mark %in% c("ac","ub")) |
                     (stage=="P12" & mark=="ub"))]
selected[,autosomal_total:=direct$autosomal_total[match(track,direct$track)]]

# 24ae.1  Retrieve all 1,055 site means from the underlying BigWigs ----
# Signal area is divided by the full interval width. A missing base
# contributes no signal. For the P12 check repeat the whole-autosome
# totals directly, since the first independent panel included adults only.
keys <- c("chrom","start","end")
stopifnot(!anyDuplicated(regions,by=keys))
values <- copy(regions[,.(chrom,start,end,direction)])
for (i in seq_len(nrow(selected))) {
  library <- selected$track[i]
  path <- selected$path[i]
  extracted <- region_signals(path,regions)
  values[,(library):=extracted$mean]
  if (selected$stage[i]=="P12") {
    sums <- vapply(seq_len(nrow(sizes)),function(j) {
      x <- read_signal_runs(path,sizes$chrom[j],sizes$length[j])
      sum(float32(x$height*(x$end-x$start)))
    },numeric(1L))
    selected$autosomal_total[i] <- sum(sums)
  }
  cat(library,"covered",sum(extracted$covered),"bases, autosomal total",
      sprintf("%.17g",selected$autosomal_total[i]),"\n")
}
stopifnot(all(selected$autosomal_total>0))
write_precise(values,file.path(out,"q1_direct.tsv.gz"))
write_precise(selected[,.(track,condition,batch,autosomal_total)],file.path(out,"q1_native_totals.tsv"))

# 24ae.2  Compare coordinate-matched means before summarizing changes ----
source_signals <- as.data.table(readRDS(file.path(nuclear,"site_values.rds")))[panel=="etv_ac"]
stopifnot(!anyDuplicated(source_signals,by=keys))
aligned <- source_signals[regions[,..keys],on=keys]
summarize_difference <- function(aligned) rbindlist(lapply(selected[stage=="adult",track],function(id) {
  a <- aligned[[id]]
  b <- values[[id]]
  stopifnot(all(is.finite(a)),all(is.finite(b)))
  data.table(track=id,n=length(a),max_abs_diff=max(abs(b-a)),
             median_rel_diff=median(abs(b-a)/pmax(abs(a),1e-9)),corr=cor(a,b))
}))
## The original 37k2 source file passed through 10 significant digits.
# Retain the comparison to the unrounded grid in a separate table.
full <- summarize_difference(aligned)
write_precise(full,file.path(out,"v2_q1_agreement_full.tsv"))
agreement <- summarize_difference(printed_table(aligned))
print(agreement)
write_precise(agreement,file.path(out,"v2_q1_agreement.tsv"))

# 24ae.3  Distinguish a common mutant factor from library-specific offsets ----
# The original checker read factors printed to five decimal places.
# Preserve that path and show what full precision changes separately.
rows <- list()
for (age in c("adult","P12")) {
  for (assay in unique(selected[stage==age,mark])) {
    metadata <- selected[stage==age & mark==assay]
    cols <- metadata$track
    ctrl <- metadata[condition=="ctrl",track]
    mut <- metadata[condition=="mut",track]
    mass <- metadata$autosomal_total
    scales <- list(lab=rep(1,nrow(metadata)),depth_lib=exp(mean(log(mass)))/mass)
    if (age=="adult") {
      paired <- native_factor(factors,assay,"mean_of_date_pairs")
      full <- native_factor(factors,assay,"mean_of_date_pairs",rounded=FALSE)
      scales$const_pair <- ifelse(cols %in% mut,2^(-paired),1)
      scales$const_full <- ifelse(cols %in% mut,2^(-full),1)
    }
    for (method in names(scales)) {
      for (response in c("loss","gain")) {
        y <- as.matrix(values[direction==response,..cols])
        adjusted <- sweep(y,2L,scales[[method]],"*")
        result <- etv_effect(adjusted,ctrl,mut,.25)
        rows[[paste(age,assay,method,response)]] <- data.table(
            stage=age,mark=assay,scale=method,direction=response,n=nrow(y),
            n_negative=sum(result$site<0),n_positive=sum(result$site>0),signal_effect=result$effect,
            factor_used=if (method=="const_pair") paired else if (method=="const_full") full else NA_real_)
      }
    }
  }
}
effects <- rbindlist(rows)
effects[,loss_minus_gain:=signal_effect[direction=="loss"]-signal_effect[direction=="gain"],
        by=.(stage,mark,scale)]
print(effects)
write_precise(effects[stage=="adult" & scale!="const_full",!"stage"],file.path(out,"v2_q1_ed9c.tsv"))
write_precise(effects[stage=="adult" & scale %in% c("const_pair","const_full")],
              file.path(out,"q1_factor_precision.tsv"))
write_precise(effects[stage=="P12",.(scale,direction,n,signal_effect)],file.path(out,"v6_q1_p12ub.tsv"))
cat("Saved the native BigWig response in",out,"\n")

