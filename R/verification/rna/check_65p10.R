# From research/R   Rscript verification/rna/check_65p10.R
source("verification/rna/meth_panel_checks.R")
checks <- list()
for (name in c("polycomb_gene_classification","polycomb_fisher_tests","polycomb_methylation_magnitude",
               "polycomb_per_chromatin_state_enrichment")) {
  x <- if (name=="polycomb_gene_classification") read_panel_file(paste0(name,".tsv.gz")) else read5(name)
  y <- read4(paste0(name,".tsv"),lab_tables)
  key <- switch(name,polycomb_gene_classification="gene",polycomb_fisher_tests="test",
                polycomb_methylation_magnitude=c("mark","direction"),"chromatin_state")
  fields <- intersect(c("p_value","q_value","wilcox_p","wilcox_q","p_state","q_state"),names(x))
  checks[[name]] <- compare_sheet(x,y,name,key,hits=fields,signed=c("mc_diff","hmc_diff",fields))
  if (length(fields)) checks[[paste(name,"tails")]] <- compare_sheet(x[c(key,fields)],y[c(key,fields)],
      paste(name,"tails"),key,atol=0,rtol=1e-8,hits=fields,signed=fields)
}
finish5(checks,"10")
