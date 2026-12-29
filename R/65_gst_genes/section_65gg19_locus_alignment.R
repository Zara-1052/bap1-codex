# 65_gst_genes/section_65gg19_locus_alignment.R
# Do the baseline models use the same 5hmCG locus as the predicted DNA call?
# Unit    One tested DNA interval with a first-batch 5hmCG measurement.
# Inputs  65gg16–18, 06e DMR calls, 66t1 H2AK119ub signal, 11a RNA release.
# Outputs 65_gst_genes/tables/{predictor_changed_genes.tsv,predictor_sensitivity.tsv,
#         predictor_sensitivity_fits.rds,atac_changed_peaks.tsv,matched_baselines.rds}.
# From research/R run
# Rscript 65_gst_genes/section_65gg19_locus_alignment.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_genes/gene_inputs.R")
source("65_gst_genes/prediction_models.R")
original <- query_genes("predictor_populations.rds")
extract <- query_genes("baseline_extract.tsv.gz")
atac <- query_genes("atac_baseline_counts.tsv.gz")
links <- query_genes("atac_baseline_links.tsv.gz")
calls <- readRDS("06_reported_regions/historical/annotations/gene_calls.rds")
ub <- read_gst("gene_ub.tsv.gz",file.path(assay_tables,"legacy86"))
rna <- read.delim("11_workbooks/tables/adult_genes.tsv")
release <- "v321"

# 1. Retain the minimum-q test, then recover its own two controls by
# chromosome, both DNA endpoints and name. Do not choose the first
# symbol occurrence when the test used a different interval.
exact <- extract %>% filter(is.finite(wt_hmc)) %>%
   transmute(gene,chr=region_chr,start=region_start,end=region_end,wt_hmc)
signal <- ub %>% transmute(gene=symbol,gb_ctrl_signal) %>% filter(is.finite(gb_ctrl_signal))
expr <- rna %>% filter(is.finite(baseMean)) %>% transmute(gene=gene_symbol,log_expression=log10(baseMean+1))
join_mark <- function(rows) {
  rows %>% inner_join(exact,by=c("gene","chr","start","end"),relationship="one-to-one") %>%
    inner_join(signal,by="gene",relationship="one-to-one")
}
paired_h <- join_mark(calls$adult_hmc)
paired_m <- join_mark(calls$adult_mc) %>%
  transmute(gene,chr,start,end,hyper_dmr=significant & mod_difference>0,
            k119ub=gb_ctrl_signal,baseline_mc=mean_mod_group1,baseline_hmc=wt_hmc,
            cpg_density=num_contexts/(end-start),log_gene_length=log10(end-start)) %>%
  inner_join(expr,by="gene",relationship="one-to-one")
m_atac <- function(geometry_name) {
  assigned <- filter(atac,geometry==geometry_name,release==.env$release)
  inner_join(paired_m,assigned,by="gene",relationship="one-to-one")
}
paired_first <- m_atac("as_written")
paired_bed <- m_atac("half_open")

# 2. Identify every peak whose assigned symbol changes after restoring
# the BED start. Keep each release comparison separate. An assignment
# switch can alter both a gene's eligibility and its numerical count.
old <- filter(links,geometry=="as_written")
bed <- filter(links,geometry=="half_open")
stopifnot(identical(old$input_row,bed$input_row))
different <- function(x,y) (is.na(x)!=is.na(y)) | (!is.na(x) & !is.na(y) & x!=y)
changed <- different(old[[release]],bed[[release]])
swaps <- data.frame(old[changed,c("input_row","chr","start","end","geneId","distanceToTSS")],
             symbol=old[[release]][changed],bed_id=bed$geneId[changed],bed_symbol=bed[[release]][changed],
             bed_distance=bed$distanceToTSS[changed])
print(head(swaps))
write_precise(swaps,file.path(gene_out,"atac_changed_peaks.tsv"))
changes <- function(before,after,field,label) {
  keys <- union(before$gene,after$gene)
  i <- match(keys,before$gene)
  j <- match(keys,after$gene)
  values <- data.frame(comparison=label,gene=keys,before=before[[field]][i],after=after[[field]][j],
       previous=!is.na(i),current=!is.na(j))
  values[different(values$before,values$after),]
}
affected <- bind_rows(
  changes(original$model23,paired_h,"wt_hmc","23 matched 5hmCG"),
  changes(original$model24,paired_first,"baseline_hmc","24 matched 5hmCG"),
  changes(original$model24,original$sensitivity$half_open_v321,"atac_count","24 ATAC BED"),
  changes(paired_first,paired_bed,"atac_count","24 ATAC BED after matching"))
print(affected)
write_precise(affected,file.path(gene_out,"predictor_changed_genes.tsv"))

# 3. The laboratory feature tables used a 15-digit handoff. Treat
# identical predictor rows as ties regardless of score rounding.
# A changing number of genes changes the AUC population.
populations <- c(list(original_h=original$model23,paired_h=paired_h),
   original$sensitivity,list(paired_first=paired_first,paired_bed=paired_bed))
saveRDS(populations,file.path(gene_out,"matched_baselines.rds"))
results <- models <- list()
for (label in names(populations)) {
  d <- populations[[label]]
  hmc <- label %in% c("original_h","paired_h")
  terms <- if (hmc) change_h else increase_m
  target <- if (hmc) "significant" else "hyper_dmr"
  for (field in names(d)[vapply(d,is.double,TRUE)])
    d[[field]] <- as.numeric(sprintf("%.15g",d[[field]]))
  for (name in names(terms)) {
    fields <- terms[[name]]
    model <- standard_logit(d,target,fields)
    id <- paste(label,name)
    keys <- do.call(paste,c(lapply(d[fields],function(x) sprintf("%a",as.numeric(x))),sep="|"))
    first <- match(keys,keys)
    score <- model$linear[first]
    models[[id]] <- list(gene=d$gene,case=d[[target]],first=first,score=score,beta=model$coefficients)
    results[[id]] <- data.frame(section=if(hmc) "23" else "24",label,model=name,n=nrow(d),
          called=sum(d[[target]]),auc=auc_ranks(score,d[[target]]),
          first_slope=unname(model$coefficients[2]),ties_shared=sum(first!=seq_along(first)))
  }
}
summary <- bind_rows(results)
before <- filter(summary,label %in% c("original_h","as_written_v321"))
summary$auc_change <- summary$auc-before$auc[match(summary$model,before$model)]
print(subset(summary,label %in% c("paired_h","paired_first","paired_bed","half_open_v321")))
write_precise(summary,file.path(gene_out,"predictor_sensitivity.tsv"))
saveRDS(models,file.path(gene_out,"predictor_sensitivity_fits.rds"))
cat("Saved",nrow(summary),"fits and all affected gene and peak records in",gene_out,"\n")
