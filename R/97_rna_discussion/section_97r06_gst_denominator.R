# 97_rna_discussion/section_97r06_gst_denominator.R
# Why does the original fivefold GST enrichment shrink after eligibility checks?
# Unit    A historical master row, jointly measured symbol or local gene.
# Inputs  65gg04 legacy assignment fields, 65ge02–03 GST tables, 65ge09 restored genes.
# Outputs 97_rna_discussion/tables/gst_{assignment.tsv.gz,odds.tsv,legacy_flags.tsv,
#         fisher_solvers.tsv,local_omissions.tsv}.
# From research/R in mariner_env run   Rscript 97_rna_discussion/section_97r06_gst_denominator.R

source("shared/precision.R")
source("63_chromatin_identity/retention.R")
input <- "65_gst_exposure/tables"
out <- "97_rna_discussion/tables"
legacy <- read.delim("65_gst_genes/tables/GST_gene_classes.tsv.gz")
selected <- read.delim(file.path(input,"old_genes.tsv.gz"))
joint <- readRDS(file.path(input,"joint_symbols.rds"))
local <- read.delim(file.path(input,"gst_genes.tsv.gz"))
threshold <- .05

# 1. The earlier workflow used the closest assigned peak's FDR with
# the sign of a weighted summary over assigned peaks. Restoring the
# sign from that individual peak and changing eligibility are separate.
i <- match(selected$gene,legacy$gene)
stopifnot(!anyNA(i),!anyDuplicated(i),!anyDuplicated(legacy$gene))
legacy <- legacy[i,]
measured <- is.finite(legacy$mecp2_nearest_fdr)
gain <- with(legacy,measured & mecp2_nearest_fdr<threshold & mecp2_mean_fold>0)
nearest <- with(legacy,measured & mecp2_nearest_fdr<threshold & nearest_fold>0)
stopifnot(all(gain==selected$up),all(measured==selected$available))
print(with(selected,table(available,up,coordinated)))
print(legacy[gain!=nearest,c("gene","mecp2_nearest_fdr","mecp2_mean_fold","nearest_fold")])
flags <- data.frame(section59=nrow(legacy),available=sum(measured),unmeasured=sum(!measured),
       unmeasured_in_joint=sum(!measured & selected$coordinated),gain_flag_changes=sum(gain!=nearest),
       tied_symbols=sum(joint$n_tied>1L),mixed_ties=sum(joint$gain_ambiguous),
       leftmost_switches=sum(joint$GST_nearest_gain!=joint$GST_by_position))
print(flags)
write_precise(flags,file.path(out,"gst_legacy_flags.tsv"))

# 2. For each population, record who can enter both sides of the
# comparison. The old outcome also excluded some coordinated calls.
# The jointly measured diagnostic keeps its older two DNA q-value gates.
arm <- function(gene,up,outcome) {
  stopifnot(!anyDuplicated(gene),!anyNA(up),!anyNA(outcome))
  data.frame(gene,up,outcome)
}
dna <- with(joint,mc_diff>0 & hmc_diff<0 & mc_q<threshold & hmc_q<threshold)
stopifnot(all(dna==joint$cg_coordination),all(local$n_local_clean>0L))
original <- arm(selected$gene,gain,selected$coordinated)
versions <- list(
  historical=original,
  available=original[measured,],
  selected_nearest=arm(selected$gene[measured],nearest[measured],selected$coordinated[measured]),
  nearest=arm(joint$gene,joint$GST_nearest_gain,dna),
  position=arm(joint$gene,joint$GST_by_position,dna),
  local=arm(local$gene,local$gain_local_new,local$new_joint))
write_precise(dplyr::bind_rows(versions,.id="definition"),file.path(out,"gst_assignment.tsv.gz"))

# 3. For the first two reported rows, condition on the margins. The
# final review recomputed the legacy table with a more precise root
# than the original fisher.test default. Retain both calculations.
cells <- function(d) {
  with(d,data.frame(gain_hits=sum(up & outcome),gains=sum(up),
                    other_hits=sum(!up & outcome),others=sum(!up)))
}
fixed_margins <- function(x) {
  a <- x$gain_hits
  b <- x$gains-a
  c <- x$other_hits
  d <- x$others-c
  tight <- retained_odds(a,b,c,d,conditional=TRUE)
  original <- fisher.test(matrix(c(a,b,c,d),2L,byrow=TRUE))
  data.frame(odds=unname(tight["estimate"]),lo=unname(tight["lo"]),hi=unname(tight["hi"]),
     default_odds=unname(original$estimate),default_lo=original$conf.int[1],
     default_hi=original$conf.int[2],p=original$p.value)
}
tables <- lapply(versions,cells)
print(tables$historical)
estimates <- do.call(rbind,lapply(names(versions),function(version) {
  x <- tables[[version]]
  data.frame(definition=version,x,fixed_margins(x))
}))
write_precise(estimates,file.path(out,"gst_fisher_solvers.tsv"))

# 4. The local row requires an assigned overlapping GST gain and uses
# eight-pool DNA calls with corrected coordinates. Its odds ratio is
# the cross-product. Its interval omits whole autosomes at fixed calls.
chromosomes <- paste0("chr",1:19)
stopifnot(setequal(local$chrom,chromosomes))
omitted <- do.call(rbind,lapply(c("none",chromosomes),function(omit) {
  x <- cells(versions$local[local$chrom!=omit,])
  odds <- with(x,gain_hits*(others-other_hits)/((gains-gain_hits)*other_hits))
  data.frame(omit,x,odds)
}))
deleted <- log(omitted$odds[-1])
half <- qt(.975,18)*sqrt(18/19*sum((deleted-mean(deleted))^2))
reported <- estimates[c("definition","gain_hits","gains","other_hits","others","odds","lo","hi")]
reported$estimator <- "conditional"
use <- reported$definition=="local"
reported[use,c("odds","lo","hi")] <- as.list(omitted$odds[1]*exp(c(0,-half,half)))
reported$estimator[use] <- "sample with chromosome deletions"
reported$slide <- reported$definition %in% c("historical","nearest","local")
print(reported)
write_precise(omitted,file.path(out,"gst_local_omissions.tsv"))
write_precise(reported,file.path(out,"gst_odds.tsv"))
cat("Saved the three reported odds ratios and distinct diagnostic choices in",out,"\n")
