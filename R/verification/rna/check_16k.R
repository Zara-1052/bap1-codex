# From research/R in mariner_env run   Rscript verification/rna/check_16k.R
suppressPackageStartupMessages(library(edgeR))
source("verification/rna/check_table.R")
ref <- "../investigations/perturbation_rna/results"
test <- "/data2/codex/work/scratch/perturbation_rna/implementation_stage_check/results"
out <- "16_external_rna/models"
plan <- read.delim("16_external_rna/tables/public_model_counts.tsv")
count_files <- c(exon = "star_counts_primary.tsv.gz",body = "body_counts_body.tsv.gz",
                 introns = "body_counts_introns.tsv.gz")
checks <- objects <- decisions <- list()
originals <- unlist(lapply(c(ref,test),function(dir) {
  list.files(dir,pattern = "_fit[.]rds$",recursive = TRUE,full.names = TRUE)
}))
originals <- grep("/public_de[^/]*/[^/]+_fit[.]rds$",originals,value = TRUE)
processed <- character()
for (i in seq_len(nrow(plan))) {
  folder <- plan$folder[i]
  measure <- sub("_nominal_block$","",basename(folder))
  target <- sub("^exon","",basename(folder))
  if (measure != "exon") target <- paste0("_",target)
  archive <- if (grepl("/implementation_check/",folder,fixed = TRUE)) test else ref
  directory <- file.path(archive,paste0("public_de",target))
  label <- plan$contrast[i]
  name <- paste(folder,label)
  cat(name,"\n")
  prior <- file.path(directory,paste0(label,"_fit.rds"))
  processed <- c(processed,prior)
  x <- readRDS(file.path(folder,paste0(label,"_fit.rds")))
  y <- readRDS(prior)
  stopifnot(identical(names(x),names(y)))
  objects[[name]] <- do.call(rbind,lapply(names(y),function(key) {
    current <- x[[key]]
    original <- y[[key]]
    equal <- identical(current,original,num.eq = FALSE)
    discrepancy <- if (equal) "" else paste(head(all.equal(current,original,tolerance = 0),3L),collapse = " | ")
    data.frame(folder,label,component = key,n_genes = nrow(y$dge$counts),n_runs = ncol(y$dge$counts),
               same_bits = equal,discrepancy)
  }))
  complete <- data.table::fread(file.path(archive,count_files[measure]),data.table = FALSE,nThread = 1,select = 1L)
  excluded <- read.delim(file.path(folder,paste0(label,"_excluded.tsv.gz")))
  stopifnot(identical(excluded$gene_id,setdiff(complete$gene_id,rownames(y$dge$counts))))
  for (suffix in c("effects.tsv.gz","logCPM.tsv.gz","normalization.tsv")) {
    file <- paste0(label,"_",suffix)
    a <- read_check(file.path(folder,file))
    b <- read_check(file.path(directory,file))
    field <- paste(name,suffix)
    checks[[field]] <- compare_sheet(a,b,field,atol = 1e-9,rtol = 1e-10,
             hits = c("FDR","QL_FDR"),signed = c("logFC","QL_logFC","mean_logCPM_difference"))
    if (suffix == "effects.tsv.gz") {
      decisions[[field]] <- do.call(rbind,lapply(c("FDR","QL_FDR"),function(key) {
        do.call(rbind,lapply(c(.01,.05),function(q) {
          use <- as.numeric(a[[key]]) < q
          previous <- as.numeric(b[[key]]) < q
          data.frame(folder,label,test = key,q,n = nrow(a),n_new = sum(use),n_old = sum(previous),
                     changed = sum(use != previous))
        }))
      }))
    }
  }
}
objects <- do.call(rbind,objects)
decisions <- do.call(rbind,decisions)
write.table(objects,"verification/rna/16k_models.tsv",sep = "\t",quote = FALSE,row.names = FALSE)
write.table(decisions,"verification/rna/16k_thresholds.tsv",sep = "\t",quote = FALSE,row.names = FALSE)
print(table(objects$component,objects$same_bits))
print(setdiff(originals,processed))
print(setdiff(processed,originals))
write_checks(do.call(rbind,checks),"verification/rna/16k.tsv")
stopifnot(setequal(processed,originals),all(objects$same_bits),all(decisions$changed == 0L))
