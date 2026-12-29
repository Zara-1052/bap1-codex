# From research/R run   Rscript verification/rna/check_10g.R
# Independent input hashes, direct gene sums, candidate omission fits and
# algebraic checks on the two joint designs.
source("verification/rna/check_table.R")
tab <- "10_rna/tables"
original <- "../investigations/rna/tables"
quant <- "/data2/codex/work/retained/rna/public_salmon"
check_dir <- "verification/rna"
hash <- function(path) digest::digest(file = path, algo = "sha256")
manifests <- c("core_input_checksums.tsv","external_reference_checksums.tsv")
receipts <- dplyr::bind_rows(lapply(manifests, function(file) {
  old <- read.delim(file.path(original,file),quote = "")
  available <- file.exists(old$path)
  matching <- rep(FALSE,nrow(old))
  matching[available] <- vapply(old$path[available], hash, character(1)) == old$sha256[available]
  data.frame(old, available, bytes_match = file.size(old$path) == old$bytes, hash_match = matching)
}))
write.table(receipts,file.path(check_dir,"10g_hashes.tsv"),sep = "\t",row.names = FALSE,quote = FALSE)
print(receipts[!receipts$hash_match,c("input","path")])
map <- read.delim(file.path(tab,"gencode_vM10_transcript_gene.tsv"))
genes <- read.delim(file.path(tab,"salmon_all_estimated_gene_fragments.tsv"))
metadata <- read.delim(file.path(tab,"public_rnaseq_biology.tsv"))
qc <- read.delim(file.path(tab,"public_salmon_qc.tsv"))
stopifnot(nrow(qc) == 24, identical(qc$accession,metadata$accession),
          identical(qc$accession,names(genes)[-1]), all(qc$library_types == "ISR"),
          all(qc$processed_pairs == qc$archive_read_pairs), !anyDuplicated(genes$gene_id),
          !anyDuplicated(map$transcript_id))
sums <- lapply(seq_len(nrow(qc)), function(i) {
  accession <- qc$accession[i]
  path <- file.path(quant,accession,"quant.sf")
  stopifnot(hash(path) == qc$quant_sf_sha256[i])
  x <- data.table::fread(path,nThread = 1)
  parent <- map$gene_id[match(x$Name,map$transcript_id)]
  stopifnot(!anyNA(parent), nrow(x) == qc$n_transcripts[i], !anyDuplicated(x$Name))
  counts <- rowsum(x$NumReads, parent, reorder = FALSE)
  stopifnot(setequal(rownames(counts),genes$gene_id))
  absolute <- abs(counts[genes$gene_id,1] - genes[[accession]])
  data.frame(accession, n = length(absolute), max_absolute = max(absolute),
             gene = genes$gene_id[which.max(absolute)])
})
recount <- do.call(rbind,sums)
write.table(recount, file.path(check_dir,"10g_recount.tsv"),sep = "\t",row.names = FALSE,quote = FALSE)
print(recount)
stopifnot(all(recount$max_absolute < 1e-6))

# Check coefficient direction against unweighted group means on the same
# normalized scale. Retain discrepant rows before counting them.
reports <- exceptions <- list()
for (age in c("p12","adult")) {
  m <- metadata[metadata$stage == age, ]
  files <- paste0("salmon_",age,"_",c("unadjusted_normalized_counts","unadjusted_genes","adjusted_genes"),".tsv")
  counts <- read.delim(file.path(tab,files[1]))
  raw <- read.delim(file.path(tab,files[2]))
  adj <- read.delim(file.path(tab,files[3]))
  stopifnot(!anyDuplicated(raw$gene_id), nrow(raw) == 48440L, identical(raw$gene_id,adj$gene_id),
            setequal(names(counts)[-1],m$accession))
  y <- raw[match(counts$gene_id,raw$gene_id), ]
  y$ctrl <- rowMeans(counts[m$accession[m$condition == "ctrl"]])
  y$mut <- rowMeans(counts[m$accession[m$condition == "mut"]])
  keep <- which(abs(y$log2FoldChange) >= .25 & y$baseMean >= 10 & y$ctrl > 0 & y$mut > 0)
  agree <- sign(y$log2FoldChange[keep]) == sign(y$mut[keep] - y$ctrl[keep])
  exceptions[[age]] <- y[keep[!agree], ]
  reports[[age]] <- data.frame(stage = age,n_ctrl = sum(m$condition == "ctrl"),n_mut = sum(m$condition == "mut"),
     n_annotation_genes = nrow(raw), n_modeled_genes = sum(raw$in_model), n_large_reported = length(keep),
     n_direction_agree = sum(agree), direction_fraction = mean(agree),
     n_unadjusted_bh_nonmissing = sum(!is.na(raw$padj)),n_adjusted_bh_nonmissing = sum(!is.na(adj$padj)))
}
write.table(do.call(rbind,exceptions),file.path(check_dir,"10g_direction_exceptions.tsv"),
            row.names = FALSE,quote = FALSE,sep = "\t")
interactions <- lapply(c("unadjusted","adjusted"), function(model) {
  estimates <- lapply(c("genotype_age_interaction","adult_genotype","early_genotype"), function(which) {
    read.delim(file.path(tab,paste0("salmon_joint_",model,"_",which,".tsv")))
  })
  stopifnot(identical(estimates[[1]]$gene_id,estimates[[2]]$gene_id),
            identical(estimates[[2]]$gene_id,estimates[[3]]$gene_id))
  diff <- estimates[[1]]$log2FoldChange -
          (estimates[[2]]$log2FoldChange - estimates[[3]]$log2FoldChange)
  data.frame(model,n_genes = sum(is.finite(diff)),
             max_abs_interaction_vs_contrast_difference = max(abs(diff),na.rm = TRUE))
})
write.table(do.call(rbind,reports),file.path(check_dir,"final_gene_model_verification.tsv"),
            row.names = FALSE,quote = FALSE,sep = "\t")
write.table(do.call(rbind,interactions),file.path(check_dir,"joint_interaction_verification.tsv"),
            row.names = FALSE,quote = FALSE,sep = "\t")
checks <- lapply(c("final_gene_model_verification.tsv","joint_interaction_verification.tsv"), function(file) {
  compare_sheet(file.path(check_dir,file), file.path(original,file),file)
})
checks[[3]] <- compare_sheet(file.path(tab,"influence.tsv"),"../reviews/rna/influence.tsv","influence",
                             atol = 1e-9,rtol = 1e-9)
write_checks(do.call(rbind, checks),file.path(check_dir,"10g.tsv"))
stopifnot(all(receipts$hash_match))
