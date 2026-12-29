# 67_snp_blocks/section_67g2_retained_scores.R
# Can the published dosage paths be reconstructed from the retained likelihood differences?
# Unit    One chromosome's reported windows in one library.
# Inputs  67b libraries and the four-significant-digit SNP likelihood and donor columns.
# Outputs 67_snp_blocks/from_scores/{dosage_paths.tsv.gz,blocks.tsv,blocks_unrounded.rds}.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67g2_retained_scores.R

source("shared/precision.R")
source("shared/formats.R")
source("67_snp_blocks/ancestry_models.R")
source_file <- "../reviews/opus_audit/snp_blocks/results/windows.tsv.gz"
out <- "67_snp_blocks/from_scores"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
libraries <- read.delim("67_snp_blocks/tables/libraries.tsv")
penalty <- 40
data.table::setDTthreads(1L)
fields <- c("lib","chrom","mb","het_vs_B6","hom_vs_het")
scores <- data.table::fread(source_file,select=fields,data.table=FALSE)
stopifnot(identical(unique(scores$lib),libraries$lib),!anyDuplicated(scores[c("lib","chrom","mb")]))

# 1. Set each window's B6 score to zero. Adding a common constant
# within a window cannot change the optimal path. Heterozygous versus
# B6 and homozygous versus heterozygous therefore suffice for the fit.
states <- c("B6","het","hom")
infer <- function(x) {
  likelihood <- cbind(B6=0,het=x$het_vs_B6,hom=x$het_vs_B6+x$hom_vs_het)
  dosage_path(likelihood,penalty)
}
first <- subset(scores,lib==libraries$lib[1] & chrom=="chr8")
first$state <- states[infer(first)+1L]
print(subset(first,mb>=43 & mb<=52))
blocks <- data.table::rleid(scores$lib,scores$chrom)
scores$dose <- NA_integer_
for (i in split(seq_len(nrow(scores)),blocks)) {
  if (any(diff(scores$mb[i])<=0)) stop("Non-ordered positions in ",scores$lib[i[1]]," ",scores$chrom[i[1]])
  scores$dose[i] <- infer(scores[i,])
}
scores$state <- states[scores$dose+1L]
print(table(scores$state))
write_precise(scores,file.path(out,"dosage_paths.tsv.gz"))

# 2. The source retains the chosen donor only for non-B6 states.
# Use those reported donor and depth fields for the conditional block
# aggregation. Do not assign a donor to a newly selected window.
measured <- data.table::fread(source_file,data.table=FALSE,na.strings=c("","NA"))
stopifnot(identical(measured$lib,scores$lib),identical(measured$mb,scores$mb),identical(measured$chrom,scores$chrom))
affected <- (scores$dose>0)!=!is.na(measured$donor)
if (any(affected)) {
  print(head(scores[affected,]))
  cat("Donor identities unavailable at",sum(affected),"reconstructed positions. Using retained states for aggregates.\n")
} else {
  measured$state <- scores$state
  measured$dose <- scores$dose
}
grouped <- genomic_blocks(measured,libraries$lib)
print(table(grouped$state,unrepresented=grouped$end_mb-grouped$start_mb>grouped$n_windows))
saveRDS(grouped,file.path(out,"blocks_unrounded.rds"))
write_precise(grouped,file.path(out,"blocks.tsv"),digits=4)
cat("Saved",nrow(grouped),"blocks aggregated from rounded fields in",out,"\n")
