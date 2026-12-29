# 26_background/section_26n_domain_grid.R
# Is the domain change larger than the quiet change within comparable
# compartments and distances from control H3K27ac peaks?
# Unit: one log2 share contrast per collection date or pair.
# Inputs: 26l library registrations, genomic strata and molecule counts.
# Outputs: tables/compartment/grid with all unit effects, support, estimates
# and sign counts. Full and historical half-pair branches remain separate.
# Working directory: research/R
# Rscript 26_background/section_26n_domain_grid.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("26_background/domain_contrasts.R")
root <- file.path(peak_result_dir("26_background","tables"),"compartment")
out <- file.path(root,"grid")
dir.create(out,showWarnings=FALSE)
study <- readRDS(file.path(root,"strata.rds"))
minimum_fragments <- 10L
example_assay <- "ub_adult"
example_date <- "2023-09-27"
definitions <- c("primary","fine","incl_lt5","coarse")
modes <- c("bins50","bins25")
routes <- c("full","half","read1")

# 26n.1  Where is a quiet comparison impossible? ----
# Control peak flanks exclude the nearest 5 kb from quiet by definition.
# Keep this distance exclusion distinct from missing PC1 and low counts.
territory <- study$territory
distance <- territory[cls==1L,.(me3_only_bins=sum(bins)),by=db][order(db)]
print(distance)
print(territory[cls==1L,.(total=sum(bins),near=sum(bins[db<2L]),
                             no_PC1=sum(bins[is.na(bins50)]))])
write_precise(distance,file.path(out,"b_domain_territory_by_distance_bin.tsv"))

# 26n.2  Follow one date through the primary calculation ----
# Select one control and one mutant on the earliest adult ub date. Every
# stratum must pass the ten-count rule in every library of that assay.
meta <- historical_units(study$libraries,requested="full")
cells <- match_cells(study,quintile="bins50",distance="primary")
example <- merge(cells,meta[assay==example_assay & unit==example_date],by="id")
example[,`:=`(log_D=log2(D/readable),log_Q=log2(Q/readable))]
example_change <- example[,.(dD=mean(log_D[genotype=="mut"])-mean(log_D[genotype=="ctrl"]),
                             dQ=mean(log_Q[genotype=="mut"])-mean(log_Q[genotype=="ctrl"])),
                          by=.(group,q,dist,domain_bins,quiet_bins)]
example_change[,contrast:=dD-dQ]
minimum <- cells[id %in% meta[assay==example_assay,id],.(minimum=min(D,Q)),by=group]
example_change <- merge(example_change,minimum,by="group")
example_change[,eligible:=domain_bins>0L & quiet_bins>0L & minimum>=minimum_fragments]
print(example_change[q>=4L])
a_effect <- example_change[q>=4L & eligible==TRUE,weighted.mean(contrast,domain_bins)]
cat("Domain minus quiet in the upper two quintiles",a_effect,"log2\n")
write_precise(example,file.path(out,"first_date_counts.tsv"))
write_precise(example_change,file.path(out,"first_date_contrasts.tsv"))

# 26n.3  Compare different weights and boundaries ----
# For dates with multiple libraries, compare genotype means of log
# shares. Also weight by control domain share, or compare the observed
# sum to a sum predicted from matched quiet changes. The sign analysis
# splits within each PC1 quintile before combining its positive and
# negative sides. These are sensitivity analyses of the same data.
specifications <- CJ(qmode=modes,dmode=definitions,split=c("quintile","sign"))
keep_strata <- all_results <- list()
for (i in seq_len(nrow(specifications))) {
  spec <- specifications[i]
  by_sign <- spec$split=="sign"
  measures <- match_cells(study,spec$qmode,spec$dmode,by_sign=by_sign)
  for (route in routes) {
    design <- historical_units(study$libraries,requested=route)
    changes <- within_strata(measures,design,minimum=minimum_fragments)
    combined <- estimate_grid(changes,by_sign)
    id <- paste(i,route)
    keep_strata[[id]] <- cbind(spec,conversion=route,changes)
    all_results[[id]] <- cbind(spec,conversion=route,combined)
  }
}
strata <- rbindlist(keep_strata)
results <- rbindlist(all_results)
primary <- results[qmode=="bins50" & dmode=="primary" & split=="quintile" &
                   weights=="territory" & estimator=="wmean"]
stopifnot(abs(primary[conversion=="full" & assay==example_assay & unit==example_date &
                      side=="A",value]-a_effect)<1e-12)
print(primary[conversion=="full",.(average=mean(value),n_negative=sum(value<0),n=.N,
                 bins_used=domain_bins_used[1L],bins_in_side=domain_bins_in_side[1L]),by=.(assay,side)])
write_precise(strata,file.path(out,"strata.tsv.gz"))
write_precise(primary,file.path(out,"primary.tsv"))
for (k in routes) write_precise(results[conversion==k,!"conversion"],
                                file.path(out,paste0(k,"_matched_contrasts_all_specs.tsv")))

# 26n.4  Separate conclusions about direction from the magnitude ----
# For each side, summarize the range of estimates across 24 specifications.
# Each date or numbered pair gets one vote in a mean. Changes in the
# number of eligible strata can alter the implied comparison population.
means <- results[,.(mean=mean(value),n_neg=sum(value<0),n=.N),
     by=.(conversion,assay,qmode,dmode,split,weights,estimator,side)]
ranges <- means[,.(mean_min=min(mean),mean_max=max(mean),n_neg_min=min(n_neg),n_neg_max=max(n_neg),
                       n_specs=.N),by=.(conversion,assay,side)]
wide <- dcast(results,assay+unit+qmode+dmode+split+weights+estimator+side~conversion,value.var="value")
wide[,`:=`(full_minus_half=full-half,read1_minus_half=read1-half,full_minus_read1=full-read1,
           changed_sign=sign(full)!=sign(half),above_003=abs(full-half)>.03)]
print(wide[,.(changes=sum(changed_sign),larger_than_003=sum(above_003),n=.N,
               max_change=max(abs(full_minus_half))),by=assay])
write_precise(means,file.path(out,"specification_means.tsv"))
write_precise(ranges,file.path(out,"sign_ranges.tsv"))
write_precise(wide,file.path(out,"conversion_changes.tsv.gz"))
cat(nrow(wide),"unit estimates per conversion. Saved",out,"\n")
