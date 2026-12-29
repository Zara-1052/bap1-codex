# 63_chromatin_identity/section_63m3_ctrl3.R
# How much evidence is there against an intact Ctrl3 or a depleted 260812 i18?
# Unit    One public H2AK119ub library or one unmatched H3K27ac preparation.
# Inputs  63d public pair keys, 63m mate-paired recount and lab-masked mm10 FASTA.
# Outputs 63_chromatin_identity/tables/{ctrl3_tests,uniform_reference,ctrl3_quasi}.tsv.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63m3_ctrl3.R

source("shared/precision.R")
source("63_chromatin_identity/locus_windows.R")
source("63_chromatin_identity/fisher_comparisons.R")
out <- "63_chromatin_identity/tables"
public <- read.delim(file.path(out,"public_direction.tsv"))
local <- subset(read.delim(file.path(out,"paired_counts.tsv")),grepl("_260812_",library))
fasta <- Sys.getenv("BAP1_LAB_FASTA","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
controls <- paste0("H2AK119ubLateCtrl",1:6)
mutants <- paste0("H2AK119ubLateMut",1:6)
test <- controls[3]
other <- controls[-3]
data.table::setDTthreads(1L)

# 1. Comparing against Ctrl4 alone controls for collection date but
# loses reference information. Preserve both flanks and duplicate keys.
contrasts <- list("Ctrl3 vs other 5 controls"=list(test,other),
                  "Ctrl3 vs same-date Ctrl4"=list(test,controls[4]),
                  "Ctrl3 vs 6 mutants"=list(test,mutants),
                  "6 mutants vs 5 controls (Ctrl3 excluded)"=list(mutants,other),
                  "6 mutants vs 6 controls (Ctrl3 included)"=list(mutants,controls))
results <- list()
for (key in c("raw","ns")) {
  for (flank in c("A","B")) {
    for (name in names(contrasts)) {
      ids <- contrasts[[name]]
      results[[length(results)+1L]] <- fisher_contrast(name,key,flank,
        locus_pair(public,ids[[1]],key,flank),locus_pair(public,ids[[2]],key,flank))
    }
  }
}
print(subset(do.call(rbind,results),key=="ns" & flank=="B"))

# 2. Treat the six controls as independent preparations. The original
# display used 1.96 despite four residual degrees of freedom. A t interval
# is coherent with the coefficient test in this small quasi-binomial fit.
counts <- as.data.frame(t(vapply(controls,function(id) locus_pair(public,id,"ns","B"),numeric(2))))
counts$library <- controls
counts$ctrl3 <- factor(controls==test)
counts$core_to_flank <- counts$core/counts$flank
reference <- glm(cbind(core,flank)~1,data=counts[counts$library!=test,],family=quasibinomial())
model <- glm(cbind(core,flank)~ctrl3,data=counts,family=quasibinomial())
coefficient <- summary(model)$coefficients[2,]
critical <- c(1.96,qt(.975,df.residual(model)))
report <- data.frame(interval=c("historical_normal","corrected_student_t"),
  reference_dispersion=summary(reference)$dispersion,df=df.residual(model),
  log_or=coefficient[1],se=coefficient[2],p=coefficient[4],odds_ratio=exp(coefficient[1]),
  lo=exp(coefficient[1]-critical*coefficient[2]),hi=exp(coefficient[1]+critical*coefficient[2]),
  row.names=NULL)
print(report)
write_precise(counts,file.path(out,"ctrl3_library_rates.tsv"))
write_precise(report,file.path(out,"ctrl3_quasi.tsv"))

# 3. i18 lacks its own same-mark cohort. The original verifier kept
# both template orientations in i18 and collapsed them in public adults.
# Compare with adult controls and mutants separately.
i18 <- locus_pair(local,"H3K27ac_260812_i18_Bap1_mut","st","B")
ctrl <- locus_pair(public,paste0("H3K27acLateCtrl",1:5),"ns","B")
mut <- locus_pair(public,paste0("H3K27acLateMut",1:5),"ns","B")
results[[21]] <- fisher_contrast("260812 i18 vs adult H3K27ac ctrl (verifier BAM recount, st key)",
                                 "st/ns","B",i18,ctrl)
results[[22]] <- fisher_contrast("260812 i18 vs adult H3K27ac mut","st/ns","B",i18,mut)
tests <- do.call(rbind,results)
write_precise(tests,file.path(out,"ctrl3_tests.tsv"))

# 4. Remove the enrichment assumption by using readable length.
# Transform a binomial interval on the core fraction to odds before
# dividing by the readable core-to-flank ratio.
regions <- locus_windows[1:4,]
ranges <- GenomicRanges::GRanges(regions$chrom,IRanges::IRanges(regions$start+1L,regions$end))
sequence <- Rsamtools::scanFa(fasta,ranges)
regions$readable <- as.integer(rowSums(Biostrings::letterFrequency(sequence,letters=c("A","C","G","T"))))
print(regions)
ratio <- regions$readable[1]/sum(regions$readable[c(2,4)])
rates <- rbind(t(vapply(local$library,function(id) locus_pair(local,id,"st","B"),numeric(2))),ctrl,mut)
summary <- data.frame(library=c(local$library,"adult H3K27ac controls","adult H3K27ac mutants"),
  rates,readable_ratio=ratio,core_flank=rates[,1]/rates[,2],relative_to_uniform=rates[,1]/rates[,2]/ratio,
  row.names=NULL)
limits <- t(vapply(seq_len(nrow(rates)),function(i) {
  bounds <- binom.test(rates[i,1],sum(rates[i,]))$conf.int
  bounds/(1-bounds)/ratio
},numeric(2)))
summary$lo <- limits[,1]
summary$hi <- limits[,2]
print(summary)
write_precise(regions,file.path(out,"masked_widths.tsv"))
write_precise(summary,file.path(out,"uniform_reference.tsv"))
cat("Saved",nrow(tests),"Fisher comparisons, dispersion estimates and uniform references in",out,"\n")
