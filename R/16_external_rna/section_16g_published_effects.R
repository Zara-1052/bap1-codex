# 16_external_rna/section_16g_published_effects.R
# Does pooled signal over a transcript reproduce the authors' reported response?
# Unit    One M11 transcript in a specific source list
# Inputs  14a perturbation and 14e development transcripts, 16f and 16f2 track measurements
# Outputs 16_external_rna/tables/m11_transcript_coverage_*
# From research/R in cleave run   Rscript 16_external_rna/section_16g_published_effects.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/pooled_effects.R")
panels <- "14_perturbations/tables"
out <- "16_external_rna/tables"
controls <- c(etv1 = "ctrl_1",top1_2b = "ctrl_2",brd4 = "ctrl",normal = "d4")
treated <- c(etv1 = "etv1",top1_2b = "top1_2b",brd4 = "brd4",normal = "d8")
features <- c("transcript_span","transcript_exons","transcript_introns")

# 16g.1  Distinguish a reported logFC from a difference of two mean logCPMs
# A transcript present in two panels contributes independently to both.
sig <- read.delim(file.path(panels,"perturbed_transcripts.tsv.gz"),quote = "")
norm <- read.delim(file.path(panels,"zhao_published_normal_transcripts.tsv.gz"),quote = "")
published <- bind_rows(transmute(sig,tx,panel = perturbation,published = logFC),
                       transmute(norm,tx,panel = "normal",published = normal_d8_minus_d4))
stopifnot(!anyDuplicated(published[c("tx","panel")]))
transcript_signal <- function(name,dir) {
  kd <- read_signal(treated[[name]],"transcript",dir)
  ctrl <- read_signal(controls[[name]],"transcript",dir)
  rows <- filter(published,panel == name)
  rows %>% inner_join(rename_with(kd,~paste0("kd_",.x),-gene_id),
                      by = c("tx" = "gene_id"),relationship = "one-to-one") %>%
    inner_join(rename_with(ctrl,~paste0("ctrl_",.x),-gene_id),
               by = c("tx" = "gene_id"),relationship = "one-to-one")
}
etv1 <- transcript_signal("etv1","16_external_rna/imported")
unmatched <- anti_join(filter(published,panel == "etv1"),etv1,by = "tx")
print(head(etv1 %>% transmute(tx,published,ctrl_transcript_span,kd_transcript_span,
                              predicted = log_response(kd_transcript_span,ctrl_transcript_span,0))))

# 16g.2  Repeat within each panel and vary the signal definition
# Only retained subjects enter agreement. A 1-unit prior permits zeros,
# while the threshold of 1 applies only to the control signal.
# Keep the archive import and the unrounded mean as separate comparisons.
transcript_agreement <- function(directory,suffix) {
effects <- agreement <- list()
for (name in names(controls)) {
  data <- transcript_signal(name,directory)
  cat(name,nrow(data),"measured,",sum(published$panel == name)-nrow(data),"absent\n")
  for (feature in features) {
    x <- data[[paste0("ctrl_",feature)]]
    y <- data[[paste0("kd_",feature)]]
    for (prior in 0:1) for (threshold in 0:1) {
      predicted <- log_response(y,x,prior)
      keep <- which(x >= threshold & is.finite(predicted))
      if (length(keep) < 5L) next
      a <- data$published[keep]
      b <- predicted[keep]
      effects[[length(effects)+1L]] <- data.frame(tx = data$tx[keep],panel = name,published = a,
                                                   predicted = b,feature,prior,threshold)
      agreement[[length(agreement)+1L]] <- data.frame(panel = name,feature,prior,threshold,n = length(keep),
        pearson = cor(a,b),spearman = cor(a,b,method = "spearman"),sign_agreement = mean(sign(a) == sign(b)),
        median_abs_deviation = median(abs(a-b)),median_signed_error = median(b-a))
    }
  }
}
agreement <- bind_rows(agreement)
print(filter(agreement,prior == 0,threshold == 0))
readr::write_tsv(agreement,file.path(out,paste0("m11_transcript_coverage_agreement",suffix,".tsv")))
readr::write_tsv(bind_rows(effects),file.path(out,paste0("m11_transcript_coverage_effects",suffix,".tsv.gz")),num_threads = 1)
agreement
}
historical <- transcript_agreement("16_external_rna/imported","")
full <- transcript_agreement("16_external_rna/coverage","_full_precision")
stopifnot(identical(full$n,historical$n),identical(full$sign_agreement,historical$sign_agreement))
cat("Largest absolute Spearman change from text import",max(abs(historical$spearman-full$spearman)),"\n")
cat("Saved transcript estimates and agreement under",out,"\n")
