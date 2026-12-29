# 69_granule_dna/section_69gd14_lambda_retention.R
# Does apparent protection at phage cytosines differ between the assays?
# Unit    A phage cytosine within a fragment from one technical lane.
# Inputs  69gd13 control alignments, candidate FASTQs, control FASTA.
# Outputs 69_granule_dna/tables/control_{readback,calls,by_assay}.tsv.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd14_lambda_retention.R

source("69_granule_dna/lambda_pairs.R")
source("69_granule_dna/lambda_summary.R")
source("69_granule_dna/endpoint_counts.R")
source("shared/precision.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
archive <- file.path(work,"retained/granule_dna/controls")
fasta <- file.path(repos,"mariner_hi-c/biomodal/emseq/EM-seq/assets/methylation_controls.fa")
out <- "69_granule_dna/tables"
controls <- "69_granule_dna/controls"
lanes <- read.delim(file.path(out,"runs.tsv"))
ref <- control_reference(fasta)
lambda <- ref$bases[ref$name=="phage_lambda" & ref$reverse==0L]
min_phred <- 20L
cycles <- 15:135
margin <- 15L

# 1. Exclude both read ends and both fragment ends. A read can
# overlap its mate, so an internal cycle can still lie near a physical
# fragment end. Keep the original event index for direct inspection.
measurements <- sampled <- list()
for (i in seq_len(nrow(lanes))) {
  lane <- lanes[i,]
  run <- lane$run
  calls <- readRDS(file.path(controls,paste0(run,".rds")))$calls
  calls$source_index <- seq_len(nrow(calls))-1L
  phage <- calls[calls$name=="phage_lambda",]
  eligible <- with(phage,phred>=min_phred & cycle %in% cycles & offset>=margin & offset<length-margin)
  selected <- phage[eligible,]
  if (i==1L) {
    print(head(phage[!eligible,]))
    print(head(selected))
  }
  reads <- read_lambda_pairs(file.path(archive,paste0(run,"_prefix")),run)
  sampled[[run]] <- check_lambda_calls(selected,reads,lambda,run)
  measurements[[run]] <- lambda_support(selected,lane,length(unique(phage$spot)))
  cat(run,nrow(selected),"eligible phage calls,",nrow(sampled[[run]]),"direct read checks\n")
}

# 2. Separate CGs and other cytosines before combining lanes. The
# pooled retention percentage uses summed numerator and denominator,
# so two lanes can carry different weights for the same preparation.
by_lane <- do.call(rbind,measurements)
keys <- c("age","chem","rule","strand","context")
first <- !duplicated(by_lane[keys])
group <- do.call(paste,by_lane[keys])
pooled <- rowsum(by_lane[c("calls","retained")],group,reorder=FALSE)
stopifnot(all(table(group)==2L))
by_assay <- data.frame(by_lane[first,keys],pooled,row.names=NULL)
by_assay$pct <- 100*by_assay$retained/by_assay$calls
print(subset(by_assay,strand=="both" & context=="CG"))
write_precise(do.call(rbind,sampled),file.path(out,"control_readback.tsv"))
write_precise(by_lane,file.path(out,"control_calls.tsv"))
write_precise(by_assay,file.path(out,"control_by_assay.tsv"))
cat("Saved the lane and pooled control estimates in",out,"\n")
# A lambda percentage does not estimate oxidation of genomic 5hmCG.
# Keep this diagnostic separate from the measurements on the mouse grid.
