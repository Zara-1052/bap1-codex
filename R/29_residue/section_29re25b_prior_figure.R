# 29_residue/section_29re25b_prior_figure.R
# Why did the first attempt to draw the sample means fail the model check?
# Unit    the difference between two library means at each age and the corresponding adjusted genotype coefficient
# Inputs  29re24 sample data, 29re10 fitted RNA effects and collection labels
# Outputs 29_residue/historical/ initial_lines.tsv and mean_impact.tsv
# From research/R in mariner_env run
# Rscript 29_residue/section_29re25b_prior_figure.R

# The historical check halted before drawing the figure.
# Use 29re25 for the adjusted display.
library(data.table)
setDTthreads(1L)
source("29_residue/rna_arms.R")
dest <- "29_residue/historical"
x <- fread(file.path(residue_root,"residue_plot_samples.tsv"))
model <- fread(file.path(residue_root,"residue_genes_initial_rna.tsv"))[
  population=="all" & selection=="confirmed" & reference=="others" &
       method=="matched" & arm=="difference" & library_set=="held"]

# 29re25b.1  Recreate the first proposed horizontal lines ----
# The raw means ignore sex, age and collection strata. The
# upper left group in panel B includes animals of different
# ages. The genotype groups need not have identical mixtures.
ordered <- c("p12","adult")
first <- x[,.(initial=mean(score),adjusted=unique(adjusted_mean),n=.N),by=.(stage,condition)]
wide <- dcast(first,stage~condition,value.var=c("initial","adjusted"))
wide <- wide[match(ordered,stage)]
wide[,raw_difference:=initial_mut-initial_ctrl]
wide[,adjusted_difference:=adjusted_mut-adjusted_ctrl]
reference <- model$estimate[match(c("early","adult"),model$age)]
wide[,expected:=reference]
wide[,discrepancy:=raw_difference-expected]
wide[,first_failed_check:=.I==1L & abs(discrepancy)>1e-8]
stopifnot(all(abs(wide$adjusted_difference-reference)<1e-8),wide$first_failed_check[1L])
print(wide)
write_precise(first,file.path(dest,"initial_lines.tsv"))
write_precise(wide,file.path(dest,"mean_impact.tsv"))
cat("Saved the unadjusted means and correction in",dest,"\n")
