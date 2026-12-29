# 65_gst_exposure/historical/section_65ge06b_width_stop.R
# Why did the first independent comparison stop?
# Unit    A peak assigned to an eligible autosomal gene.
# Inputs  65ge04 membership and 66q1 peak widths.
# Outputs 65_gst_exposure/historical/{first_width_failure.tsv,wider_peaks.tsv}.
# From research/R run
# Rscript 65_gst_exposure/historical/section_65ge06b_width_stop.R

source("65_gst_exposure/local_inputs.R")
d <- read_local("eligibility_analyzed.tsv.gz")
peak <- subset(gst_input(),SYMBOL %in% d$gene & seqnames %in% autosomes)
folder <- "65_gst_exposure/historical"

# The old verifier assumed that "401" fixed the observed width.
# Stop at that condition before calculating any comparative statistic.
failed <- tryCatch({
    stopifnot(!anyNA(peak$SYMBOL),all(peak$end-peak$start==400))
    NULL
  },error=function(e) conditionMessage(e))
if (is.null(failed)) stop("The archived width failure did not occur")
wider <- subset(peak,end-start!=400,select=c(SYMBOL,input_row,seqnames,start,end,width,Fold,FDR))
result <- data.frame(assigned=nrow(peak),outside_width=nrow(wider),reason=failed)
print(result)
print(head(wider))
write_precise(result,file.path(folder,"first_width_failure.tsv"))
write_precise(wider,file.path(folder,"wider_peaks.tsv"))
cat("Saved the original failed check and all wider records in",folder,"\n")
