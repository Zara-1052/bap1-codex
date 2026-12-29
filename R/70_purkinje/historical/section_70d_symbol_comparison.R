# 70_purkinje/historical/section_70d_symbol_comparison.R
# How did the older gene-body threshold produce an apparent loss of 5hmCG?
# Unit: one shared gene name, including cases with differing coordinates.
# Inputs: 70b adult profiles, 70c adult lab ratios and the archived lab handoff.
# Outputs: 70_purkinje/historical/{connected,archived_input}/
# matched_genes.tsv, statistics.tsv, estimates.rds and state_tests.tsv
# Working directory: research/R
# Rscript 70_purkinje/historical/section_70d_symbol_comparison.R
# Historical only. Use 70e onward to evaluate the denominator and coverage.

suppressPackageStartupMessages(library(dplyr))
source("70_purkinje/share_comparison.R")
source("shared/precision.R")
source("shared/binary64_text.R")
out <- "70_purkinje/historical"
lab <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/biomodal/downstream")
name <- "demethylation_ratio_all_genes.tsv"
inputs <- c(connected=file.path(out,name),archived_input=file.path(lab,"plots/visualizations/tables",name),
           binary64=file.path(out,"binary64",name))
tet <- read.delim(file.path(out,"tet_ko_gene_signal.tsv"))

# 1. Begin with the new input tables. A symbol is a historical
# identifier here. Keep unmatched and spatially conflicting records.
bap1 <- read.delim(inputs["connected"])
unmatched <- bind_rows(Bap1=anti_join(bap1,tet,by="gene"),Purkinje=anti_join(tet,bap1,by="gene"),.id="source")
positions <- inner_join(select(bap1,gene,chr,start,end),select(tet,gene,chr,start,end),
         by="gene",suffix=c("_lab","_tet"),relationship="one-to-one") %>%
   mutate(same=chr_lab==chr_tet & start_lab+1L==start_tet & end_lab==end_tet)
print(filter(positions,!same))
write_precise(unmatched,file.path(out,"unmatched.tsv.gz"))
write_precise(positions,file.path(out,"symbol_coordinates.tsv.gz"))

# 2. Divide each change by its own control share, floored again
# at 0.01. Keep the label separately from any actual signal test.
matched <- join_shares(bap1,tet)
i <- match(matched$gene,tet$gene)
apparent <- matched$relative_delta_tet== -1
print(table(apparent,positive_knockout_H=tet$hmc_ko[i]>0))
print(filter(matched,gene=="Lypla1"))
print(response_bins(matched))

# 3. Recover the comparisons against zero, rank models, conditional
# subset, quantile slopes and chromatin-state tests for both text
# input histories, plus the 70c2 decimal replay. These describe the earlier formula.
for (version in names(inputs)) {
  left <- read.delim(inputs[version])
  right <- tet
  if (version=="binary64") {
    left <- read_fields64(inputs[version],c("ratio_ctrl","ratio_mut","delta_ratio"))
    right <- read_fields64(file.path(out,"tet_ko_gene_signal.tsv"),c("ratio_wt","ratio_ko","delta_ratio_tet"))
  }
  d <- join_shares(left,right)
  fits <- compare_shares(d)
  print(fits$summary)
  print(fits$diagnostics)
  print(fits$states)
  folder <- file.path(out,version)
  dir.create(folder,showWarnings=FALSE)
  ordered <- arrange(d,delta_ratio_bap1)
  file <- file.path(folder,"matched_genes.tsv")
  if (version=="binary64") write_fields64(ordered,file) else
         write.table(ordered,file,sep="\t",quote=FALSE,row.names=FALSE)
  write_precise(data.frame(metric=names(fits$summary),value=unname(fits$summary)),
                file.path(folder,"statistics.tsv"))
  write_precise(fits$states,file.path(folder,"state_tests.tsv"))
  saveRDS(list(genes=d,fit=fits),file.path(folder,"estimates.rds"))
  cat(nrow(d),"matched symbols saved in",folder,"\n")
}
