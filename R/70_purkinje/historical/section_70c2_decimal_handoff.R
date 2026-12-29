# 70_purkinje/historical/section_70c2_decimal_handoff.R
# Can intermediate arithmetic in the text reader explain the earlier last digits?
# Unit: an adult regional estimate, then a previously annotated gene.
# Inputs: adult vM25 M and H DMRs and the historical geometry from 70c.
# Outputs: 70_purkinje/historical/binary64/{lab_shares.rds,demethylation_ratio_all_genes.tsv}
# Working directory: research/R
# Rscript 70_purkinje/historical/section_70c2_decimal_handoff.R
# Historical numerical audit only. It does not establish the original platform.

suppressPackageStartupMessages(library(dplyr))
source("shared/binary64_text.R")
root <- "70_purkinje"
out <- file.path(root,"historical/binary64")
dir.create(out,showWarnings=FALSE)
directory <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),
   "mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results",
   "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818")
states <- readRDS(file.path(root,"tables/lab_shares.rds"))
fields <- c("mean_mod_group_1","mean_mod_group_2","mod_difference","dmr_qvalue")

# 1. Apply the same column conversion and spatial selection to
# every symbol. Read both input tables from the initial release.
load_mark <- function(mark) {
  path <- file.path(directory,paste0("DMR_",mark,"_control__mutant_20260402_191818.bed"))
  d <- read_fields64(path,fields)
  d %>% group_by(Name) %>% slice_min(dmr_qvalue,n=1L,with_ties=FALSE) %>%
    ungroup() %>% mutate(significant=dmr_qvalue<.05)
}
m <- load_mark("mc") %>% transmute(gene=Name,chr=paste0("chr",Chromosome),start=Start,end=End,
    mc_ctrl=mean_mod_group_1,mc_mut=mean_mod_group_2,mc_diff=mod_difference,mc_q=dmr_qvalue,mc_sig=significant)
h <- load_mark("hmc") %>% transmute(gene=Name,h_chr=paste0("chr",Chromosome),h_start=Start,h_end=End,
    hmc_ctrl=mean_mod_group_1,hmc_mut=mean_mod_group_2,hmc_diff=mod_difference,hmc_q=dmr_qvalue,hmc_sig=significant)

# 2. Recalculate every share and decision. Reuse a state only for
# an identical symbol and both exact measurement intervals.
keys <- c("gene","chr","start","end","h_chr","h_start","h_end")
joined <- inner_join(m,h,by="gene",relationship="one-to-one") %>%
   mutate(total_ctrl=mc_ctrl+hmc_ctrl,total_mut=mc_mut+hmc_mut,
          ratio_ctrl=hmc_ctrl/total_ctrl,ratio_mut=hmc_mut/total_mut,delta_ratio=ratio_mut-ratio_ctrl,
          dmr_status=case_when(mc_sig & hmc_sig~"Both mC+hmC DMR",mc_sig~"mC DMR only",
                    hmc_sig~"hmC DMR only",TRUE~"Not DMR")) %>%
   filter(total_ctrl>=.01 | total_mut>=.01,is.finite(ratio_ctrl),is.finite(ratio_mut),is.finite(delta_ratio)) %>%
   left_join(select(states,all_of(keys),chromatin_state),by=keys,relationship="one-to-one") %>%
   arrange(delta_ratio)
stopifnot(!anyNA(joined$chromatin_state),identical(joined$gene,states$gene),
     identical(joined$dmr_status,states$dmr_status),all(sign(joined$delta_ratio)==sign(states$delta_ratio)))
print(head(joined[c("gene","mc_ctrl","hmc_ctrl","ratio_ctrl","ratio_mut","delta_ratio")]))
saveRDS(joined,file.path(out,"lab_shares.rds"))
output <- joined %>% select(-h_chr,-h_start,-h_end)
write_fields64(output,file.path(out,"demethylation_ratio_all_genes.tsv"))
cat(nrow(output),"genes with the binary64 text boundary in",out,"\n")
