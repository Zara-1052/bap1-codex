# 28_spike/section_28z_review_estimates.R
# Which statements in the joint assay review depend on a denominator,
# date choice or clip filter? Recreate the printed figures from the
# independent R measurements and the historical display precisions.
# Unit: one quotation in the second assay review.
# Inputs: 25e and 25g identity and comparison evidence, 25d/i/k/o
# tables and 28y calibration recounts.
# Outputs: tables/recount/review_numbers.tsv and interval inputs.
# Working directory: research/R
# Rscript 28_spike/section_28z_review_estimates.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
review <- "verification/chromatin"
assays <- "25_assays/tables"
out <- "28_spike/tables/recount"
read <- function(file) fread(file,na.strings=c("NA",""))
# Preserve the original item keys for an exact crosswalk. Numerical
# work precedes printing, except where a rounded file was the input.
entry <- function(item,value) data.table(item=item,value=as.character(value))
between <- function(x,format="%.3f-%.3f") sprintf(format,min(x,na.rm=TRUE),max(x,na.rm=TRUE))
printed <- function(x,format) as.numeric(sprintf(format,x))

# 28z.1  Establish the record counts before comparing responses ----
manifest <- read(file.path(review,"25e_registered.tsv"))
recount <- read(file.path(review,"25g_recount_vs_original.tsv"))
spike <- c("expansion_libraries.tsv","pilot_libraries.tsv")
other <- c("align_records",spike,"qname_prefixes")
identity <- rbind(
  entry("identity rows total",nrow(manifest)),
  entry("identity rows failing",sum(!manifest$ok)),
  entry("manifest rows with SRR",sum(!is.na(manifest$srr))-sum(manifest$source %in% other)),
  entry("manifest rows without public record (RING1B)",sum(manifest$check=="no public record (lab-only)")),
  entry("spike library rows",sum(manifest$source %in% spike)),
  entry("sha256 rows",sum(startsWith(manifest$check,"sha256"))),
  entry("qname rows",sum(manifest$source=="qname_prefixes")),
  entry("other_assays compared values",nrow(recount)),
  entry("other_assays max abs diff",sprintf("%.2e",max(recount$absdiff))))
print(identity)

# 28z.2  Measure same-label contrasts in both directions ----
null <- read(file.path(assays,"reassignment/null_pairs.tsv"))
null[,domain:=printed(get("raw::me3_only"),"%.4f")]
null[,quiet:=printed(get("raw::quiet"),"%.4f")]
ub <- null[assay=="H2AK119ub_adult_reference" & startsWith(kind,"same label")]
ub[,magnitude:=abs(domain-quiet)]
same <- entry("adult H2AK119ub same-date same-label |me3_only - quiet| range",between(ub$magnitude))
for (which in c("same label (ctrl)","same label (mut)")) {
  d <- ub[kind==which][order(date)]
  values <- paste(sprintf("%s: %.3f",as.character(d$date),d$magnitude),collapse="; ")
  same <- rbind(same,entry(paste("adult H2AK119ub",which,"|me3_only - quiet| by date"),substr(values,1L,200L)))
}
m <- null[assay=="H3K27me3_adult" & kind=="same label (mut)",max(abs(domain))]
mean_abs <- read(file.path(assays,"reassignment/null_pairs_abs_summary.tsv"))[startsWith(kind,"same label")]
adjusted <- grep("^adj::",names(mean_abs),value=TRUE)
scores <- function(x) round(as.numeric(as.matrix(x[,..adjusted]))*1000)/1000
same <- rbind(same,entry("adult H3K27me3 same-date mutant |raw domain share| difference",sprintf("%.3f",m)),
     entry("same-label mean |adj| range over assays and cells",between(scores(mean_abs))),
     entry("RING1B ctrl/ctrl and mut/mut mean |adj| range",between(scores(mean_abs[assay=="RING1B_adult"]))))

# 28z.3  Restrict the numerator to the same readable bin universe ----
pairing <- read(file.path(assays,"reassignment/pairing_sensitivity.tsv"))[cohort=="all" & original_pairing]
overlay <- list()
for (name in sort(unique(pairing$assay))) for (cls in c("ov_up","ov_down")) {
  earlier <- pairing[assay==name & quantity==cls]
  revised <- pairing[assay==name & quantity==paste0(cls,"_readable")]
  stopifnot(nrow(earlier)==1L,nrow(revised)==1L)
  adj <- printed(c(earlier$adj_mean,revised$adj_mean),"%.5g")
  raw <- printed(c(earlier$raw_mean,revised$raw_mean),"%.5g")
  prefix <- paste("overlay basis",name,cls)
  overlay[[prefix]] <- rbind(
      entry(paste(prefix,"adj mixed -> readable"),sprintf("%+.3f -> %+.3f (diff %+.3f)",adj[1],adj[2],diff(adj))),
      entry(paste(prefix,"raw mixed -> readable"),sprintf("%+.4f -> %+.4f",raw[1],raw[2])))
}
calibration <- read(file.path(out,"spike_recount_libraries.tsv"))
counts <- rbindlist(lapply(c("mapq0","nomask","margin0","strict_no_mm10"),function(type) {
  relative <- 100*(calibration[[type]]/calibration$primary-1)
  entry(paste("spike",type,"relative to primary, %"),between(relative,"%.2f to %.2f"))
}))

# 28z.4  Contrast equal-date intervals with library-level intervals ----
# Recompute date differences from integer counts. The denominator
# cancels for the within-library domain-to-quiet comparison only.
library_fit <- read(file.path(assays,"uncertainty/library_level_all.tsv"))
cells <- readRDS(file.path(assays,"all_counts.rds"))[version=="full"]
cells[,domain:=me3_only/readable_total]
cells[,quiet:=(quiet_genic+quiet_inter)/readable_total]
models <- data.table(name=c("H3K27me3_adult","H3K27me3_adult","H2AK119ub_adult_reference"),
                     measure=c("share me3_only","me3_only - quiet","me3_only - quiet"))
intervals <- differences <- list()
for (i in seq_len(nrow(models))) {
  model <- models[i]
  d <- cells[assay==model$name]
  d[,y:=if(model$measure=="share me3_only")log2(domain) else log2(domain/quiet)]
  dates <- d[,.(effect=mean(y[genotype=="mut"])-mean(y[genotype=="ctrl"])),by=date][order(date)]
  n <- nrow(dates)
  estimate <- mean(dates$effect)
  h <- qt(.975,n-1L)*sd(dates$effect)/sqrt(n)
  fitted <- library_fit[assay==model$name & subset=="all" & quantity==model$measure]
  stopifnot(nrow(fitted)==1L)
  value <- printed(c(fitted$estimate,fitted$lo,fitted$hi),"%.4f")
  id <- paste(model$name,model$measure)
  differences[[id]] <- cbind(comparison=id,dates)
  intervals[[id]] <- rbind(
     entry(paste(id,"date-level: values"),paste(sprintf("%+.3f",dates$effect),collapse=",")),
     entry(sprintf("%s date-level mean [t(%d) 95%%]",id,n-1L),
           sprintf("%+.3f [%+.3f, %+.3f]",estimate,estimate-h,estimate+h)),
     entry(sprintf("%s library-level [t(%d) 95%%]",id,fitted$df),
           sprintf("%+.3f [%+.3f, %+.3f]",value[1L],value[2L],value[3L])))
}
write_precise(rbindlist(differences),file.path(out,"review_differences.tsv"))

# 28z.5  Quantify the half-pair and strand sensitivities ----
depth <- read(file.path(assays,"half_pair_depth.tsv"))
bias <- read(file.path(assays,"direction/strand_bias.tsv"))[assay!="H3K27ac_P12"]
vars <- c("quiet","me3_only","active","ov_up","ov_down")
effect <- read(file.path(assays,"direction/paired_changes.tsv"))[
      assay!="H3K27ac_P12" & class %in% c(vars,"hox")]
effect[,delta:=printed(historical,"%.5f")-printed(full,"%.5f")]
changes <- effect[,.(value=mean(delta)),by=.(assay,class)]
orientation <- rbind(
   entry("opus half files: rows / full rows",between(depth$ratio_raw,"%.4f-%.4f")),
   entry("opus half files: unique / full unique",between(depth$ratio_unique,"%.4f-%.4f")),
   entry("orientation bias |log2 fwd/rev| max over classes and overlays",
         sprintf("%.4f",max(abs(printed(as.matrix(bias[,..vars]),"%.5f"))))),
   entry("orientation bias |log2 fwd/rev| max Hox",sprintf("%.4f",max(abs(printed(bias$hox,"%.5f"))))),
   entry("opus half vs full: max |pair effect difference|",sprintf("%.4f",max(abs(effect$delta)))),
   entry("opus half vs full: max |mean effect difference|",sprintf("%.4f",max(abs(changes$value)))))
summary <- rbind(identity,same,rbindlist(overlay),counts,rbindlist(intervals),orientation)
stopifnot(!anyDuplicated(summary$item))
print(counts)
write_precise(summary,file.path(out,"review_numbers.tsv"))
cat("Saved",nrow(summary),"assay-review values in",out,"\n")
