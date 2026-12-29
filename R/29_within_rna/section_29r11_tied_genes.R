# 29_within_rna/section_29r11_tied_genes.R
# Can numerical cancellation turn an exact tie into a gene direction?
# Unit    One weighted gene and assay definition after intronic filtering.
# Inputs  29r03 counts, 29r05 and 29r08 gene contributions, 29r06 masks,
#         29r10a–b independent refits using the original numerical settings.
# Outputs 29_within_rna/tables/count_tie_summaries.tsv and count_tie_records.tsv.gz.
# From research/R in mariner_env run
# Rscript 29_within_rna/section_29r11_tied_genes.R

library(data.table)
setDTthreads(1L)
source("29_within_rna/position_estimates.R")
source("29_within_rna/exact_count_ties.R")
tables <- "29_within_rna/tables"
refitted <- "29_within_rna/historical"
d <- readRDS("29_coding/tables/profiles_initial_map30.rds")$blocks
rna <- rna_input(d,tables)
flags <- fread(file.path(tables,"within_rna_annotation.tsv.gz"))

# 29r11.1  Confirm whether each distinct nominated pair has zero local change ----
# For example, when comparing average logs with offset 0.5, equate
# products of 2*count+1 across genotypes and positions. A strictly
# positive weight cannot give a nonzero change to a pair with equal
# products. No tolerance or display precision enters this criterion.
pairs <- list()
for (driver in c("k36","me1")) {
  pairs[[driver]] <- fread(file.path(refitted,paste0(driver,"_refitted_pairs.tsv.gz")))
  p <- pairs[[driver]]
  stopifnot(identical(d$id[p$h],p$id),identical(d$id[p$l],p$id))
}
unique_pairs <- unique(rbindlist(lapply(pairs,function(p) p[,.(h,l)])))
tests <- tie_tests(unique_pairs,rna)
print(head(cbind(unique_pairs,opposite_tied=tests$opposite$meanlog)))
cat(nrow(unique_pairs),"distinct oriented pairs before filtering\n")

# 29r11.2  Require a proof for every contributing split of a gene ----
# Some probabilities differ from one by less than floating-point
# precision. If exact equality is unproven, retain the numerical
# direction and flag any disagreement between the two fitting methods.
results <- differences <- list()
for (panel in c("primary","sensitivity")) {
  name <- if (panel=="primary") "within_rna_effects.tsv" else "within_rna_distribution.tsv"
  file <- if (panel=="primary") "gene_contributions.tsv.gz" else "restriction_contributions.tsv.gz"
  original <- fread(file.path(refitted,name))
  historical <- fread(file.path(refitted,file))
  native <- fread(file.path(tables,file))
  stopifnot(identical(historical$id,native$id),identical(historical$index,native$index))
  for (j in which(original$source %in% rna_labels)) {
    info <- original[j]
    limit <- if (panel=="primary") info$minimum_bp else 10000L
    exclude <- if (panel=="primary") "all" else info$exclude
    p <- pairs[[info$driver]]
    usable <- rna$blocks$intron_bp>=limit
    if (exclude!="all") usable <- usable & !flags[[exclude]]
    p <- p[usable[h] & usable[l]]
    test <- tests[[info$source]][[info$measure]]
    ix <- unique_pairs[p,on=c("h","l"),which=TRUE]
    stopifnot(!anyNA(ix),!is.null(test))
    per_gene <- p[,.(proven=all(test[ix[.I]]),splits=.N),by=id]
    values <- historical[index==j]
    linked <- per_gene[match(values$id,id)]
    stopifnot(identical(values$id,linked$id))
    values[,proven_tie:=linked$proven]
    values[,contributing_splits:=linked$splits]
    values[,native_difference:=native[index==j,local_difference]]
    values[,sign_disagreement:=sign(native_difference)!=sign(local_difference)]
    values[,corrected:=fifelse(proven_tie,0,local_difference)]
    stopifnot(sum(values$local_difference<0)==info$n_negative,sum(values$local_difference>0)==info$n_positive)
    stamp <- data.table(panel=panel,driver=info$driver,minimum_bp=limit,exclude=exclude,
                        source=info$source,measure=info$measure)
    summary <- values[,.(genes=.N,provable_ties=sum(proven_tie),
        negative=sum(local_difference<0),positive=sum(local_difference>0),
        corrected_negative=sum(corrected<0),corrected_positive=sum(corrected>0),
        negative_mass=sum(mass[local_difference<0]),corrected_negative_mass=sum(mass[corrected<0]),
        corrected_median=median(corrected),historical_median=median(local_difference),
        changed=sum(corrected!=local_difference),largest_residual=max(c(0,abs(corrected-local_difference))),
        different_signs=sum(sign_disagreement),unresolved_signs=sum(sign_disagreement & !proven_tie))]
    results[[length(results)+1L]] <- cbind(stamp,summary)
    changed <- values[sign_disagreement | corrected!=local_difference]
    if (nrow(changed)) differences[[length(differences)+1L]] <- cbind(stamp,changed)
  }
}

# 29r11.3  Keep this correction separate from the fitted model ----
# The diagnostic sign tally is calculated after the library model.
# Replacing a proven zero changes no sample, weight or interval.
changes <- rbindlist(differences)
summary <- rbindlist(results)
print(summary[,.(changes=sum(changed),largest=max(largest_residual),
                 sign_disagreement=sum(different_signs),unresolved=sum(unresolved_signs)),by=panel])
print(summary[panel=="primary" & minimum_bp==10000L & measure=="meanlog",
       .(driver,source,genes,negative,positive,corrected_negative,corrected_positive)])
write_precise(summary,file.path(tables,"count_tie_summaries.tsv"))
write_precise(changes,file.path(tables,"count_tie_records.tsv.gz"))
cat("Saved",nrow(changes),"individual records requiring inspection in",tables,"\n")
