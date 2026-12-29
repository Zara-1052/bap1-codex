# 65_gst_genes/section_65gg14_baseline_batches.R
# How much of the negative baseline association could arise from using the same controls twice?
# Unit    One 5hmCG gene interval with separate male and female pools in each batch.
# Inputs  06a adult gene release, laboratory section 91 PC1 and CG table.
# Outputs 65_gst_genes/tables/{batch_measurements.rds,baseline_genes.tsv.gz,
#         baseline_exclusions.tsv,baseline_coupling.tsv,baseline_omissions.tsv}.
# From research/R run
# Rscript 65_gst_genes/section_65gg14_baseline_batches.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_genes/gene_inputs.R")
source("65_gst_genes/chromosome_effects.R")
source_genes <- read.delim("06_reported_regions/historical/adult_genes.tsv.gz",check.names=FALSE)
shifts <- read_lab("91_per_gene_shift_stoichiometry.tsv")
print(head(source_genes[c("chrom","start","end","name","hmc_delta")]))

# 1. Inspect the first batch at a single locus. An absent pool makes
# the corresponding genotype mean missing. A share uses the classified
# sum from the same two genotype means, not all modified cytosines.
male <- source_genes[["evoC-Bap1-ctrl-M_hmc"]]
female <- source_genes[["evoC-Bap1-ctrl-F_hmc"]]
first <- (male+female)/2
print(head(data.frame(male,female,first)))
data <- source_genes
for (batch in 1:2) {
  suffix <- if (batch==1) "" else "-B2"
  field <- function(group,mark) paste0(group,"_",mark,"_b",batch)
  for (mark in c("mc","hmc")) {
    for (group in c("ctrl","mut")) {
      columns <- paste0("evoC-Bap1-",group,"-",c("M","F"),suffix,"_",mark)
      data[[field(group,mark)]] <- (data[[columns[1]]]+data[[columns[2]]])/2
    }
    data[[field("delta",mark)]] <- data[[field("mut",mark)]]-data[[field("ctrl",mark)]]
  }
  for (group in c("ctrl","mut")) {
    h <- data[[field(group,"hmc")]]
    m <- data[[field(group,"mc")]]
    data[[field(group,"share")]] <- ifelse(h+m>0,h/(h+m),NA_real_)
  }
  data[[field("delta","share")]] <- data[[field("mut","share")]]-data[[field("ctrl","share")]]
}
stopifnot(identical(first,data$ctrl_hmc_b1))
saveRDS(data,file.path(gene_out,"batch_measurements.rds"))

# 2. The older assignment table has no DNA coordinates. Use only
# unique names in this comparison. Report lost genes and validate the
# signed DNA change before asking about baseline coupling.
one <- filter(data,!duplicated(name),!duplicated(name,fromLast=TRUE))
excluded <- anti_join(shifts,one,by=c("gene_name"="name"))
genes <- inner_join(shifts,one,by=c("gene_name"="name"),relationship="one-to-one") %>%
  mutate(name=gene_name,legacy_ctrl_mean=hmc_ctrl_level,legacy_mut_minus_ctrl=hmc_diff)
stopifnot(max(abs(genes$hmc_diff-genes$hmc_delta))<1e-10)
cat(nrow(excluded),"excluded by symbol ambiguity or absence\n")
print(head(excluded))
write_precise(excluded,file.path(gene_out,"baseline_exclusions.tsv"))
write_precise(genes,file.path(gene_out,"baseline_genes.tsv.gz"))

# 3. Correlate ranks on available pairs, including the nonautosomal
# records before the omission analysis. Recompute ranks within every
# omission. Off-diagonal rows have no shared control measurements.
baseline <- function(x,y) {
  use <- is.finite(genes[[x]]) & is.finite(genes[[y]])
  d <- genes[use,c("chrom",x,y)]
  association <- function(z) cor(z[[x]],z[[y]],method="spearman")
  sensitivity <- delete_autosomes(d,association)
  list(result=data.frame(predictor=x,outcome=y,n=nrow(d),rho=association(d),
       autosome_rho=sensitivity$center,chr_omit_low=sensitivity$low,chr_omit_high=sensitivity$high),
       omitted=data.frame(predictor=x,outcome=y,as.data.frame(t(sensitivity$omissions))))
}
opposite <- baseline("ctrl_hmc_b1","delta_hmc_b2")
print(opposite$result)
effects <- list(baseline("ctrl_hmc_b1","delta_hmc_b1"),opposite,
                baseline("ctrl_hmc_b2","delta_hmc_b1"),baseline("ctrl_hmc_b2","delta_hmc_b2"),
                baseline("legacy_ctrl_mean","legacy_mut_minus_ctrl"))
result <- bind_rows(lapply(effects,"[[","result"))
print(result)
write_precise(result,file.path(gene_out,"baseline_coupling.tsv"))
write_precise(bind_rows(lapply(effects,"[[","omitted")),file.path(gene_out,"baseline_omissions.tsv"))
cat("Saved",nrow(genes),"matched gene records and five baseline tests in",gene_out,"\n")
