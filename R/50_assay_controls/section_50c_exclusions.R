# 50_assay_controls/section_50c_exclusions.R
# Does the relationship between pUC19 error and genomic non-CG
# measurements survive a change in which control reads are counted?
# Unit: a library. One response value per genomic context.
# Inputs: 50a control reports, 50b alignments.
# Outputs: 50_assay_controls/tables/{puc19_samples,regression,regression_values}.tsv
# Working directory: research/R
# Rscript 50_assay_controls/section_50c_exclusions.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "50_assay_controls/tables"
meta <- readRDS(file.path(tables,"library_key.rds"))$samples
left <- 237L
right <- 309L
sites <- data.table::fread(file.path(tables,"puc19_cg.tsv.gz"),data.table=FALSE)
reads <- data.table::fread(file.path(tables,"puc19_reads.tsv.gz"),data.table=FALSE)
marks <- c("mc","hmc","modc")
fields <- c("denominator",marks)

# 1. A positional mask excludes every read at a position. Omitting a
# junction discards the whole alignment, even outside the 72 bp span.
# The two procedures therefore have different totals.
one_library <- function(info) {
  a <- sites[sites$release==info$release & sites$sample_id==info$sample_id,]
  b <- reads[reads$release==info$release & reads$sample_id==info$sample_id,]
  base <- a$puc19_pos0
  positions <- list(all_sites=rep(TRUE,nrow(a)),mask_72bp=base<left | base>=right,
                    mask_112bp=base<left-20 | base>=right+20)
  near <- with(b,(left_clip>=5 & abs(start-left)<=2) | (right_clip>=5 & abs(end-right)<=2))
  alignments <- list(exclude_junctions=!b$junction,only_junctions=b$junction,
                  no_clip_ge10=b$left_clip<10 & b$right_clip<10,exclude_near_breaks=!near)
  sums <- list()
  for (key in names(positions))
    sums[[key]] <- data.frame(filter=key,as.list(colSums(a[positions[[key]],fields])),n_reads=NA_integer_)
  for (key in names(alignments)) {
    selected <- alignments[[key]]
    sums[[key]] <- data.frame(filter=key,as.list(colSums(b[selected,fields])),n_reads=sum(selected))
  }
  counts <- bind_rows(sums)
  stopifnot(all(counts[1,fields]==counts[4,fields]+counts[5,fields]))
  for (mark in marks) {
    ratio <- 100*counts[[mark]]/ifelse(counts$denominator>0,counts$denominator,NA_real_)
    stopifnot(abs(ratio[1]-100*(1-info[[paste0("dqs_puc19_",mark,"_specificity")]]))<.0002)
    counts[[paste0(mark,"_pct")]] <- ratio
  }
  data.frame(counts,sample_id=info$sample_id,condition=info$condition,batch=info$batch,sex=info$sex,
             chg_pct=info$modality_summary_chg_autosomes_modc,
             chh_pct=info$modality_summary_chh_autosomes_modc,release=info$release)
}
print(one_library(meta[which(meta$condition=="mutant")[1],]))
library_counts <- bind_rows(lapply(seq_len(nrow(meta)),function(i) one_library(meta[i,])))
write_precise(library_counts,file.path(tables,"puc19_samples.tsv"))

# 2. Preserve the original false positive rate in the all-site fit.
# That release used the rounded specificity report. Other fits use
# the direct read or strand counts. Keep the genomic y-values fixed.
current <- filter(library_counts,release=="current")
print(current %>% group_by(condition,filter) %>%
  summarise(across(all_of(fields),sum),.groups="drop"))
samples <- filter(meta,release=="current")
i <- match(current$sample_id,samples$sample_id)
values <- current %>% filter(filter!="only_junctions") %>%
  mutate(error_pct=if_else(filter=="all_sites",100*(1-samples$dqs_puc19_modc_specificity[
                match(sample_id,samples$sample_id)]),modc_pct))
stopifnot(!anyNA(values$error_pct),all(table(values$filter)==8))
original <- filter(values,filter=="all_sites")
model <- lm(chg_pct~error_pct,data=original)
print(coef(model))
cat("Original CHG R-squared",summary(model)$r.squared,"\n")

# 3. The implied change is the fitted slope times the genotype gap in
# measured control error. The regression pools both genotypes, which
# can themselves explain a correlation. Repeat after each omission.
fit_gap <- function(x,context,omitted) {
  use <- x$sample_id!=omitted
  control <- x$error_pct[use]
  response <- x[[paste0(context,"_pct")]][use]
  mutant <- x$condition[use]=="mutant"
  slope <- sum((control-mean(control))*(response-mean(response)))/sum((control-mean(control))^2)
  intercept <- mean(response)-slope*mean(control)
  r <- cor(control,response)
  delta <- function(z) mean(z[mutant])-mean(z[!mutant])
  data.frame(filter=x$filter[1],context,omitted,n=length(control),r,r2=r^2,
             slope,intercept,delta_puc19_pp=delta(control),delta_apparent_ch_pp=delta(response),
             implied_delta_pp=slope*delta(control))
}
fits <- list()
for (method in sort(unique(values$filter),method="radix")) {
  panel <- values[values$filter==method,]
  for (context in c("chh","chg")) for (omitted in c("none",panel$sample_id))
    fits[[paste(method,context,omitted)]] <- fit_gap(panel,context,omitted)
}
regression <- bind_rows(fits)
print(filter(regression,omitted=="none") %>% dplyr::select(filter,context,r2,
                                    delta_puc19_pp,delta_apparent_ch_pp,implied_delta_pp))
write_precise(values,file.path(tables,"regression_values.tsv"))
write_precise(regression,file.path(tables,"regression.tsv"))
cat(nrow(regression),"all-library and leave-one-out regressions in",tables,"\n")
