# 67_snp_blocks/section_67h3_donor_options.R
# Where could the early addition of two-strain hypotheses change the donor choice?
# Unit    Each retained library-Mb winner and the candidate names available before and after expansion.
# Inputs  67a strains, 67g2 dosage and released donor winners. Full 67d/f inputs permit a new restricted fit.
# Outputs 67_snp_blocks/earlier/{donor_models,donor_choices}.tsv and paired_donors.tsv.gz.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67h3_donor_options.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("67_snp_blocks/ancestry_models.R")
out <- "67_snp_blocks/earlier"
input <- "../reviews/opus_audit/snp_blocks/results/windows.tsv.gz"
panel <- read.delim("67_snp_blocks/mgp_files.tsv")
scores <- read.delim("67_snp_blocks/from_scores/dosage_paths.tsv.gz")
fields <- c("lib","chrom","mb","window_best","donor","shared_site_reads")
data.table::setDTthreads(1L)
choices <- data.table::fread(input,select=fields,data.table=FALSE,na.strings=c("","NA"))
stopifnot(identical(scores[1:3],choices[1:3]))

# 1. The old fits were overwritten. The later implementation still
# defines the 23 single-strain candidates (including B6) and the 55
# two-strain candidates added afterward. A pair supplies half of
# each strain's ALT indicator for the specified SNP.
bits <- setNames(bitwShiftL(1L,seq_len(nrow(panel))-1L),panel$strain)
b6 <- c("C57BL_6NJ","C57BL_10J")
classical <- bits[!names(bits) %in% b6]
pairs <- combn(names(classical),2L)
single <- c("B6",paste0("het:",names(classical)),paste0("hom:",names(classical)))
two <- paste0("het:",pairs[1,],"/",pairs[2,])
models <- data.frame(hypothesis=c(single,two),in_first=c(rep(TRUE,length(single)),rep(FALSE,length(two))))
stopifnot(all(choices$window_best %in% models$hypothesis))
write_precise(models,file.path(out,"donor_models.tsv"))

# 2. At a fixed error rate, a winning single-strain score remains
# maximal if the search space shrinks. A winning pair needs missing
# runner-up scores or the original site data to infer its replacement.
# Count a window-level winner separately from the donor assigned
# *after* the Viterbi dosage constraint in the final model.
choices$state <- scores$state
choices$measured <- choices$shared_site_reads>=10L
choices$pair_best <- choices$window_best %in% two
choices$pair_selected <- !is.na(choices$donor) & grepl("/",choices$donor,fixed=TRUE)
choices$observations <- 1L
summary <- aggregate(cbind(observations,pair_best,pair_selected)~state+measured,choices,sum)
print(summary)
write_precise(summary,file.path(out,"donor_choices.tsv"))
write_precise(subset(choices,pair_best | pair_selected),file.path(out,"paired_donors.tsv.gz"))

# 3. Optional full-panel sensitivity. Compare the restricted and
# expanded candidate maxima using *the same* first error update
# estimated from the expanded hypotheses. This isolates the candidate
# list. It cannot recover the complete overwritten calling procedure.
if (identical(Sys.getenv("SNP_PILEUP_PANEL"),"full")) {
  chromosomes <- paste0("chr",c(1:19,"X"))
  sites <- do.call(rbind,lapply(file.path("67_snp_blocks/sites",paste0(chromosomes,".rds")),readRDS))
  winners <- lapply(unique(choices$lib),function(id) {
    reads <- readRDS(file.path("67_snp_blocks/counts",paste0(id,".rds")))
    x <- window_patterns(sites,reads,bits[b6])
    patterns <- unique(x$pattern)
    design <- donor_design(patterns,classical)
    z <- design$dosage
    stopifnot(identical(colnames(z),models$hypothesis))
    group <- data.table::rleid(x$ci,x$mb)
    i <- match(x$pattern,patterns)
    initial <- window_likelihood(x,group,.002+.996*z,i)
    background <- (apply(initial,1,max)-initial[,1])[group]<5
    error <- max(1e-4,sum(x$alt[background])/max(sum(x$n[background]),1))
    scores <- window_likelihood(x,group,error+(1-2*error)*z,i)
    reduced <- scores[,models$in_first,drop=FALSE]
    old <- max.col(reduced,ties.method="first")
    new <- max.col(scores,ties.method="first")
    first <- !duplicated(group)
    data.frame(lib=id,chrom=chromosomes[x$ci[first]+1L],mb=x$mb[first],error,
      restricted=single[old],expanded=models$hypothesis[new],
      gain=apply(scores,1,max)-apply(reduced,1,max))
  })
  write_precise(do.call(rbind,winners),file.path(out,"restricted_fit.tsv.gz"))
}
cat("Saved the candidate definitions and limits of the historical comparison in",out,"\n")
