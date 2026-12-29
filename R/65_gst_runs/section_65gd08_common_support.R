# 65_gst_runs/section_65gd08_common_support.R
# How much does the February-to-August association depend on which genes are tested?
# Unit    A gene measured by a specified GST definition and a signed joint DNA call.
# Inputs  65gd07 original and corrected labels, 65ge09 DNA differences.
# Outputs 65_gst_runs/tables/gene_releases/{v_g3_local.tsv,v_g3_local_restored.tsv,
#         log_odds_changes.tsv,geometric_populations.tsv,exposure_differences.tsv}.
# From research/R run
# Rscript 65_gst_runs/section_65gd08_common_support.R

source("65_gst_runs/gene_releases.R")
genes <- read_local("restored_assignments.rds")
groups <- release_table("overlap_labels.rds")
rules <- c("assigned","overlap")
versions <- c("written","restored")

# 1. The independent review used ordinary Woolf intervals with genes
# treated as independent. Keep those limits separate from the chromosome
# intervals in 65gd06. Positive continuous contrasts mean more change
# in GST gain genes than in other measured genes.
summarize <- function(g,eligible,label) {
  stopifnot(identical(g$gene,genes$gene),all(!eligible | g$measured))
  x <- g$gain[eligible]
  y <- genes$new_joint[eligible]
  a <- sum(x & y)
  b <- sum(x & !y)
  c <- sum(!x & y)
  d <- sum(!x & !y)
  stopifnot(min(a,b,c,d)>0)
  log_or <- log(a/b)-log(c/d)
  error <- sqrt(1/a+1/b+1/c+1/d)
  gap <- function(mark) mean(mark[eligible][x])-mean(mark[eligible][!x])
  data.frame(estimate=label,gain_joint=a,gain_n=a+b,rest_joint=c,rest_n=c+d,
        odds=exp(log_or),lo=exp(log_or-1.96*error),hi=exp(log_or+1.96*error),
        mc_contrast=gap(genes$mc_delta),hmc_contrast=gap(genes$hmc_delta),n_universe=sum(eligible))
}
first <- groups[["feb assigned"]]$restored
print(summarize(first,first$measured,"February assigned and local"))

# 2. Restrict each release in turn to genes with either measurement in
# the other release. The old log-odds fraction attributes the initial
# restriction to eligibility and leaves August-only genes in the last step.
estimates <- sizes <- change <- list()
for (version in versions) for (rule in rules) {
  feb <- groups[[paste("feb",rule)]][[version]]
  aug <- groups[[paste("aug",rule)]][[version]]
  common <- feb$measured & aug$measured
  label <- paste(version,rule)
  result <- rbind(summarize(feb,feb$measured,paste0(rule,": Feb")),
             summarize(aug,aug$measured,paste0(rule,": Aug")),
             summarize(feb,common,paste0(rule,": Feb restricted to Aug universe")),
             summarize(aug,common,paste0(rule,": Aug restricted to Feb universe")))
  estimates[[label]] <- data.frame(version,rule,result)
  sizes[[label]] <- data.frame(version,rule,feb=sum(feb$measured),aug=sum(aug$measured),
        common=sum(common),feb_only=sum(feb$measured & !common),aug_only=sum(aug$measured & !common))
  log_odds <- log(result$odds)
  difference <- log_odds[1]-log_odds[2]
  change[[label]] <- data.frame(version,rule,february=log_odds[1],restricted=log_odds[3],
      august=log_odds[2],drop=difference,restriction_share=(log_odds[1]-log_odds[3])/difference,
      common_measurement_share=(log_odds[3]-log_odds[4])/difference,
      aug_only_share=(log_odds[4]-log_odds[2])/difference)
}
summary <- do.call(rbind,estimates)
population <- do.call(rbind,sizes)
differences <- do.call(rbind,change)
print(population)
print(differences)
stopifnot(all(abs(rowSums(differences[c("restriction_share","common_measurement_share","aug_only_share")])-1)<1e-12))
write_precise(population,file.path(releases_dir,"geometric_populations.tsv"))
write_precise(differences,file.path(releases_dir,"log_odds_changes.tsv"))
old <- subset(summary,version=="written")
current <- subset(summary,version=="restored")
stopifnot(identical(old$estimate,current$estimate))
write_precise(old,file.path(releases_dir,"v_g3_local.tsv"))
write_precise(current,file.path(releases_dir,"v_g3_local_restored.tsv"))

# 3. Preserve the full denominator and numerical effects of the
# one-base change. No new FDR threshold is introduced.
fields <- c("gain_joint","gain_n","rest_joint","rest_n","odds","lo","hi",
             "mc_contrast","hmc_contrast","n_universe")
delta <- data.frame(current["estimate"],current[fields]-old[fields])
print(delta)
write_precise(delta,file.path(releases_dir,"exposure_differences.tsv"))
cat("Saved all 16 measurements and two decompositions in",releases_dir,"\n")
