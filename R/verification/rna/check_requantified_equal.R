# From research/R in cleave run   Rscript verification/rna/check_requantified_equal.R
# Repeat every fitted family and cutoff. A changed BH-adjusted value may
# reflect eligibility and independent filtering as well as the gene's counts.
suppressPackageStartupMessages(library(dplyr))
out <- "verification/rna/requantified"
old <- "10_rna/equal_samples"
fresh <- "10_rna/requantified/equal_samples"
read_tsv <- function(path) data.table::fread(path,data.table = FALSE,nThread = 1)
common_old <- read.delim(file.path(old,"common_counts.tsv"))$gene_id
common_new <- read.delim(file.path(fresh,"common_counts.tsv"))$gene_id
ids <- union(common_old,common_new)
changed_family <- data.frame(gene_id = ids,retained = ids %in% common_old,fresh = ids %in% common_new) %>%
  filter(retained != fresh)
readr::write_tsv(changed_family,file.path(out,"common_family_changes.tsv"))
cat(length(common_old),length(common_new),"common genes,",nrow(changed_family),"membership changes\n")

# Reconstruct the fixed-family BH corrections separately for each branch.
extract_calls <- function(fit,common,scope) {
  if (scope == "common") {
    fit <- fit[match(common,fit$gene_id), ]
    stopifnot(!anyNA(fit$gene_id))
    fit$q <- p.adjust(ifelse(is.na(fit$p),1,fit$p),method = "BH")
    fit$bounded_q <- p.adjust(ifelse(is.na(fit$bounded_p),1,fit$bounded_p),method = "BH")
  }
  fit$q_only <- !is.na(fit$q) & fit$q < .05
  fit$q_and_1.5_fold <- fit$q_only & abs(fit$logFC) > log2(1.5)
  fit$test_1.5_fold <- !is.na(fit$bounded_q) & fit$bounded_q < .05
  fit
}
all_results <- changes <- measurements <- list()
files <- list.files(file.path(old,"fits"),pattern = "\\.tsv.gz$")
stopifnot(length(files) == 46L,identical(files,list.files(file.path(fresh,"fits"),pattern = "\\.tsv.gz$")))
for (file in files) {
  id <- sub("_(unadjusted|adjusted)\\.tsv.gz$","",file)
  model <- sub("^.*_(unadjusted|adjusted)\\.tsv.gz$","\\1",file)
  a <- read_tsv(file.path(old,"fits",file))
  b <- read_tsv(file.path(fresh,"fits",file))
  paired <- inner_join(a,b,by = "gene_id",suffix = c("_old","_new"),relationship = "one-to-one")
  for (field in c("logFC","SE","p","q","bounded_p","bounded_q")) {
    x <- paired[[paste0(field,"_old")]]
    y <- paired[[paste0(field,"_new")]]
    delta <- abs(y-x)
    j <- which.max(delta)
    measurements[[length(measurements)+1L]] <- data.frame(id,model,field,n_common = nrow(paired),
      tests_lost = nrow(a)-nrow(paired),tests_gained = nrow(b)-nrow(paired),
      changed_missing = sum(xor(is.na(x),is.na(y))),changed_both_defined = sum(x != y,na.rm = TRUE),
      median_abs = median(delta,na.rm = TRUE),max_abs = delta[j],gene = paired$gene_id[j])
  }
  for (scope in c("standard","common")) {
    left <- extract_calls(a,common_old,scope)
    right <- extract_calls(b,common_new,scope)
    joined <- full_join(left,right,by = "gene_id",suffix = c("_old","_new"),relationship = "one-to-one")
    decisions <- c("q_only","q_and_1.5_fold","test_1.5_fold")
    for (criterion in decisions) {
      x <- coalesce(joined[[paste0(criterion,"_old")]],FALSE)
      y <- coalesce(joined[[paste0(criterion,"_new")]],FALSE)
      changed <- x != y
      reversed <- x & y & sign(joined$logFC_old) != sign(joined$logFC_new)
      entry <- data.frame(id,model,scope,criterion)
      all_results[[length(all_results)+1L]] <- data.frame(entry,old_n = sum(x),new_n = sum(y),
         old_up = sum(joined$logFC_old[x] > 0),new_up = sum(joined$logFC_new[y] > 0),
         lost = sum(x & !y),gained = sum(!x & y),reversed = sum(reversed))
      j <- which(changed | reversed)
      if (length(j)) changes[[length(changes)+1L]] <- data.frame(entry,old_called = x[j],new_called = y[j],
         joined[j,c("gene_id","logFC_old","logFC_new","q_old","q_new","bounded_q_old","bounded_q_new")])
    }
  }
}
summary <- bind_rows(all_results) %>% arrange(id,model,scope,criterion)
for (path in c(old,fresh)) {
  reported <- read.delim(file.path(path,"equal_n.tsv")) %>% arrange(id,model,scope,criterion)
  stopifnot(nrow(reported) == 276L,identical(summary[1:4],reported[1:4]))
  if (path == old) stopifnot(all(summary$old_n == reported$n),all(summary$old_up == reported$up))
  if (path == fresh) stopifnot(all(summary$new_n == reported$n),all(summary$new_up == reported$up))
}
summary$change <- summary$new_n-summary$old_n
print(summary %>% filter(grepl("^adult_[1-7]",id)) %>% group_by(model,scope,criterion) %>%
        summarise(old_median = median(old_n),new_median = median(new_n),min_change = min(change),
                  max_change = max(change),reversed_calls = sum(reversed),.groups = "drop"))
readr::write_tsv(summary,file.path(out,"equal_sample_changes.tsv"))
readr::write_tsv(bind_rows(changes),file.path(out,"equal_sample_gene_decisions.tsv.gz"),num_threads = 1)
readr::write_tsv(bind_rows(measurements),file.path(out,"equal_sample_fields.tsv"))
