# 29_ub_dependence/section_29x07_conditional_effects.R
# Is the H3K36me2 contrast larger at H2AK119ub gains in each age group?
# Unit    a weighted K36 difference per H3K27me3 library followed by a genotype comparison by age
# Inputs  29x03 fitted groups, 29x04 first fit and 29x06 individual outcome profiles
# Outputs 29_ub_dependence/tables/ cross sample levels and effects, plus initial BFGS effect sensitivity
# From research/R in mariner_env run
# Rscript 29_ub_dependence/section_29x07_conditional_effects.R

library(data.table)
setDTthreads(1L)
source("29_ub_dependence/h3k27me3_contrasts.R")
out <- exposure_root
studies <- c("primary","external","acetyl","access","amount","first")

# 29x07.1  Inspect the direct comparison in one library before averaging ----
# Subtract the high-minus-low K36 effect at the comparison
# sites from the corresponding effect at ub gains. Pair the
# two subtractions within each library, even in held splits.
d <- exposure_panel("primary")$d
primary <- fread(file.path(out,"cross_primary_weights.tsv.gz"),dec=".")
w <- primary[definition=="split" & method=="matched",..four]
first <- read_assays("ub")$map30
y <- first$values$ratio[match(d$landmark,first$landmark),]
values <- crossprod(as.matrix(w),y)
contrast <- k36_contrasts(log2(values))
print(cbind(sample=first$ids,as.data.table(t(values)),as.data.table(contrast)))
print(age_effect(contrast$interaction[1:8],contrast$interaction[9:16]))

# 29x07.2  Repeat over each cohort and permitted response scale ----
# At accessibility and acetylation summits this first analysis
# used only the plotted tracks. Direct acetylation counts are
# reserved for the separate small-change analysis in 29x09.
for (study in studies) {
  panel <- if (study=="first") "primary" else study
  folder <- if (study=="first") file.path(out,"first") else out
  d <- exposure_panel(panel)$d
  assay <- labels[[panel]]
  signals <- read_assays(assay)
  if (assay!="ub") signals <- signals["plot"]
  prefix <- file.path(folder,paste0("cross_",panel,"_"))
  weights <- fread(paste0(prefix,"weights.tsv.gz"),dec=".")
  sets <- split(weights,by=c("definition","method"),sorted=TRUE)
  draws <- chromosome_draws(d$chrom)
  results <- list()
  for (method in names(signals)) {
    data <- signals[[method]]
    i <- match(d$landmark,data$landmark)
    stopifnot(!anyNA(i),!anyDuplicated(i))
    for (tab in sets) {
      stopifnot(identical(tab$landmark,d$landmark),identical(tab$chrom,d$chrom),
         all(tab$center==d$center & tab$positive==d$positive),uniqueN(tab$usable_splits)==1L)
      w <- as.matrix(tab[,..four])
      stopifnot(all(w[!d$positive,3:4]==0),all(w[d$positive,1:2]==0))
      for (metric in names(data$values)) {
        y <- data$values[[metric]][i,]
        stamp <- data.table(panel,definition=tab$definition[1L],fit=tab$method[1L],mode=method,
          scale=metric,n_eligible=nrow(d),splits=tab$usable_splits[1L],positive=sum(rowSums(w)>0),
          nchrom=uniqueN(d$chrom))
        results[[length(results)+1L]] <- estimate_four(y,w,data$ids,d$chrom,metric,draws,stamp)
      }
    }
  }
  estimates <- rbindlist(lapply(results,"[[","estimates"))
  samples <- rbindlist(lapply(results,"[[","samples"))
  print(estimates[fit=="matched" & scale=="ratio" & contrast=="interaction",
              .(panel,definition,mode,early,adult,adult_low,adult_high,interaction,low,high)])
  write_precise(estimates,paste0(prefix,"effects.tsv"))
  write_precise(samples,paste0(prefix,"samples.tsv.gz"))

  # 29x07.3  Quantify what the extra numerical refinement changes ----
  if (study=="primary") final <- copy(estimates)
  if (study=="first") {
    key <- c("panel","definition","fit","mode","scale","contrast")
    shift <- merge(estimates,final,by=key,suffixes=c("_before","_after"))
    stopifnot(nrow(shift)==nrow(final),nrow(final)==nrow(estimates))
    shift[,change:=adult_after-adult_before]
    shift[,interval_changed:=(adult_low_after>0)!=(adult_low_before>0) |
                                (adult_high_after<0)!=(adult_high_before<0)]
    print(shift[,.(n=.N,max_shift=max(abs(change)),intervals=sum(interval_changed))])
    write_precise(shift,file.path(folder,"refinement_effects.tsv"))
  }
}
cat("Saved both age effects and their direct difference in",out,"\n")
