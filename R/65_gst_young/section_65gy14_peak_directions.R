# 65_gst_young/section_65gy14_peak_directions.R
# Does a larger adult genotype difference predict a larger early difference at the same peak?
# Unit    One autosomal adult region, with six mutant-minus-control log2 ratios.
# Inputs  65ga02 depths, 65ga08 q15 counts, 65gy13 memberships.
# Outputs 65_gst_young/tables/ effects_slopes.tsv, effects_signs.tsv, site_ratios.rds,
#         slope_omissions.tsv and matched_peak_rates.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_young/section_65gy14_peak_directions.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_runs/input_tables.R")
source("65_gst_runs/fragment_sets.R")
source("65_gst_runs/age_ratios.R")
source("65_gst_young/library_contrasts.R")
lib <- read_gst("library_size.tsv")
peaks <- read_gst("adult_peak_sets.rds",young_tables)
x <- gst_counts("adult","q15")
stopifnot(identical(colnames(x),lib$track),identical(peaks$rid,gst_region("adult")$rid))

# 1. Scale counts to the mean autosomal q15 library size across
# all thirty samples. A one-count offset is added to each group's
# normalized mean. The 14 adult samples jointly define the predictor.
norm <- sweep(x,2,lib$frag_q15/mean(lib$frag_q15),"/")
adult <- lib$stage=="adult" & lib$batch %in% c(250724,250917)
ctrl <- which(adult & lib$genotype=="ctrl")
mut <- which(adult & lib$genotype=="mut")
predictor <- log_ratio(norm,mut,ctrl)
base <- log2(rowMeans(norm[,ctrl])+1)
strata <- strength_deciles(base)
measured <- data.frame(rid=peaks$rid,base,strata,predictor)
for (run in runs) {
  sample <- group_positions(lib,run)
  measured[[run]] <- log_ratio(norm,sample$mut,sample$ctrl)
}
print(head(measured))
print(table(strata,peaks$lab_up))
saveRDS(measured,file.path(young_tables,"site_ratios.rds"))

# 2. A detection threshold can compress an early effect. Estimate
# the slope at all regions and separately at adult calls. July shares
# libraries with the predictor, whereas April is held out.
slopes <- dropped <- ratios <- list()
groups <- list(lab_sig=peaks$FDR<threshold,all_regions=rep(TRUE,nrow(peaks)))
for (scope in names(groups)) {
  use <- groups[[scope]]
  fits <- numeric()
  leave <- list()
  for (run in runs) {
    y <- measured[[run]]
    fits[run] <- slope(predictor[use],y[use])
    leave[[run]] <- vapply(autosomes,function(ch) {
      selected <- use & peaks$chrom!=ch
      slope(predictor[selected],y[selected])
    },0)
    id <- paste(scope,run)
    dropped[[id]] <- data.frame(scope,run,omitted=autosomes,slope=leave[[run]])
    slopes[[id]] <- data.frame(scope,n_sites=sum(use),run,slope=fits[run],
           jackknife(fits[run],leave[[run]]),pearson=cor(predictor[use],y[use]),row.names=NULL)
  }
  for (early in c("P13","P12")) for (later in c("a260404","a250724")) {
    ratio <- fits[early]/fits[later]
    deletion <- leave[[early]]/leave[[later]]
    name <- paste0("ratio_",early,"/",later)
    id <- paste(scope,name)
    ratios[[id]] <- data.frame(scope,n_sites=sum(use),run=name,slope=ratio,
                               jackknife(ratio,deletion),row.names=NULL)
    dropped[[id]] <- data.frame(scope,run=name,omitted=autosomes,slope=deletion)
  }
}
summary <- bind_rows(c(slopes,ratios))
print(summary)
write_precise(summary,file.path(young_tables,"effects_slopes.tsv"))
write_precise(bind_rows(dropped),file.path(young_tables,"slope_omissions.tsv"))

# 3. Match adult regions with weak evidence of a change (FDR > 0.5)
# to the control abundance distribution of the selected set. A zero
# difference is retained and counted as agreeing with neither sign.
reports <- stratified <- list()
for (name in c("lab_up","lab_down")) {
  sign_expected <- if(name=="lab_up") 1 else -1
  selected <- peaks[[name]]
  reference <- peaks$lab_ns
  for (run in runs) {
    y <- measured[[run]]
    same <- sign(y)==sign_expected
    bins <- data.frame(strata,selected,reference,same) %>% group_by(strata) %>%
       summarise(n_selected=sum(selected),n_reference=sum(reference),
         rate=mean(same[reference]),.groups="drop") %>%
       mutate(weight=n_selected/sum(n_selected),site_set=name,run=run)
    if (any(bins$n_selected>0 & bins$n_reference==0)) {print(bins);stop("Missing comparator decile")}
    id <- paste(name,run)
    stratified[[id]] <- bins
    reports[[id]] <- data.frame(site_set=name,run,n_sites=sum(selected),
      frac_expected_sign=mean(same[selected]),frac_expected_sign_ns_matched=sum(bins$rate*bins$weight),
      frac_zero=mean(y[selected]==0),mean_y=mean(y[selected]),mean_y_ns=mean(y[reference]))
  }
}
print(bind_rows(reports))
write_precise(bind_rows(reports),file.path(young_tables,"effects_signs.tsv"))
write_precise(bind_rows(stratified),file.path(young_tables,"matched_peak_rates.tsv"))
cat("Saved effects and the reference decile weights in",young_tables,"\n")
