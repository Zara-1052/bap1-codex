# 46_ring_dna/historical/section_46m_covariate_error.R
# Why did the earliest fitted adult difference depart from its batch mean?
# Unit: a region set, support rule, modification and genotype contrast.
# Inputs: 46l unrounded means and corrected model estimates, 01a labels.
# Outputs: 46_ring_dna/historical/{incorrect_run_lab,consequences}.tsv.gz,
# changed_decisions.tsv. Historical diagnosis only.
# Working directory: research/R
# Rscript 46_ring_dna/historical/section_46m_covariate_error.R

suppressPackageStartupMessages(library(dplyr))
source("shared/age_effects.R")
source("shared/precision.R")
source("46_ring_dna/pool_effects.R")
tables <- "46_ring_dna/tables"
history <- "46_ring_dna/historical"
pools <- dna_pools()
input <- readRDS(file.path(tables,"cross_inputs.rds"))

# 1. Restore the invalid term in the contrast vector. Marginal levels
# at half male and half batch 2 are legitimate. Their difference has
# a zero coefficient on both covariates.
previous <- age_comparisons(t(input$means),pools,invalid_first_fit=TRUE)
corrected <- age_comparisons(t(input$means),pools)
old <- data.frame(input$header,previous,input$means,check.names=FALSE,row.names=NULL)
write_precise(old,file.path(history,"incorrect_run_lab.tsv.gz"))
i <- with(input$header,which(panel=="ring" & direction=="gain" & region=="core" &
                             support=="lab" & within=="any" & mark=="total"))
print(data.frame(first=previous$adult[i],corrected=corrected$adult[i],batch1=previous$batch1[i],
                 batch2=previous$batch2[i],direct=previous$adult_mut[i]-previous$adult_ctrl[i]))
stopifnot(all(previous$age_ctrl==corrected$age_ctrl),all(previous$age_mut==corrected$age_mut))

# 2. The group sizes, locus changes, cortical estimates and genomic
# intervals were computed without this vector. Compare estimates and
# interval decisions for the two genotype terms and their interaction.
differences <- list()
for (term in c("P12","adult","age_interaction")) {
  fields <- paste0(term,c("","_se","_lo","_hi"))
  x <- setNames(previous[fields],c("first","first_se","first_lo","first_hi"))
  y <- setNames(corrected[fields],c("corrected","corrected_se","corrected_lo","corrected_hi"))
  differences[[term]] <- data.frame(input$header,term,x,y) %>%
    mutate(change=corrected-first,absolute=abs(change),se_change=corrected_se-first_se,
         sign_changed=sign(first)!=sign(corrected),
         interval_changed=(first_lo*first_hi<=0)!=(corrected_lo*corrected_hi<=0))
}
effects <- bind_rows(differences)
summary <- effects %>% group_by(term) %>% summarise(rows=n(),changed_over_1e_5=sum(absolute>1e-5),
    largest=max(absolute),max_se_change=max(abs(se_change)),signs=sum(sign_changed),
    intervals=sum(interval_changed,na.rm=TRUE),.groups="drop")
print(summary)
write_precise(effects,file.path(history,"consequences.tsv.gz"))
write_precise(summary,file.path(history,"changed_decisions.tsv"))
cat("Superseded fit and its consequences in",history,"\n")
