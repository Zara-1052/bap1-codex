# 65_methylation_context/section_65m01_contexts.R
# Which adult intervals were tested, and how do the six annotations overlap themselves?
# Unit    One GENCODE vM25 annotation row or one laboratory DMR row.
# Inputs  Run-5 mm10 BEDs and metadata, 01a DNA sample identities.
# Outputs 65_methylation_context/tables/{sample_order,inputs,context_calls,duplicate_rows}.tsv
#         and {tested,annotated}.rds.
# From research/R in mariner_env run   Rscript 65_methylation_context/section_65m01_contexts.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/context_inputs.R")
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
sheet <- file.path(modality,"metadata.tsv")
pools <- readRDS("01_measurements/tables/library_qc.rds") %>% filter(stage=="adult")
meta <- read.delim(sheet)
q_limit <- .05

# 1. The laboratory extract interleaves controls and mutants. The
# reconstructed count table groups by genotype, sex and then batch.
stopifnot(setequal(meta$sample_id,pools$sample_id),!anyDuplicated(meta$sample_id))
meta$release_order <- seq_len(nrow(meta))
samples <- meta[match(pools$sample_id,meta$sample_id),]
stopifnot(identical(samples$condition,pools$condition),all(samples$sex==pools$sex),
          all(samples$batch==pools$batch),all(table(samples$condition,samples$sex,samples$batch)==1))
print(cbind(samples,pool_contrasts(samples)))
write_precise(samples,file.path(tables,"sample_order.tsv"))

# 2. A coordinate can repeat in the same context. Compare the two mark
# files row by row, then keep that order. A coordinate join alone would
# expand duplicate shores and shelves into many-to-many combinations.
tested <- annotated <- report <- duplicates <- list()
files <- sheet
for (context in contexts) {
  beds <- vapply(marks,function(m) bed_file(context,m),"")
  profiles <- vapply(marks,function(m) fraction_file(context,m),"")
  receipt <- Sys.glob(file.path(dirname(beds[1]),"modality_metadata_*.json"))
  job <- jsonlite::read_json(receipt,simplifyVector=TRUE)
  stopifnot(job$modality_version=="1.0.0",grepl("--covariates sex batch",job$command,fixed=TRUE),
            grepl("--filter-context-depth 10",job$command,fixed=TRUE),
            all(basename(beds) %in% basename(job$output_files)))
  files <- c(files,unname(beds),unname(profiles),annotation_file(context),receipt)
  ann <- read_bed(annotation_file(context))
  mc <- read_bed(beds["mc"])
  hmc <- read_bed(beds["hmc"])
  mismatch <- which(arm_key(mc)!=arm_key(hmc) | mc$num_contexts!=hmc$num_contexts)
  if (length(mismatch) || nrow(mc)!=nrow(hmc)) {
    print(head(mc[mismatch,keys]))
    stop("Different tested rows for ",context)
  }
  ann$annotation_row <- seq_len(nrow(ann))-1L
  ann$tested <- arm_key(ann) %in% arm_key(mc)
  ann$duplicate <- duplicated(ann[keys])
  annotated[[context]] <- ann
  z <- data.frame(row=seq_len(nrow(mc))-1L,mc[c(keys,"num_contexts","mean_coverage")],
                  name=if ("Name" %in% names(mc)) mc$Name else NA_character_)
  z$context <- context
  auto <- z$Chromosome %in% autosomes
  sex_chromosome <- z$Chromosome %in% c("X","Y")
  stopifnot(all(auto | sex_chromosome),all(arm_key(z) %in% arm_key(ann)))
  dup <- duplicated(z[keys])
  for (mark in marks) {
    source <- if (mark=="mc") mc else hmc
    fields <- c("mean_mod_group_1","mean_mod_group_2","mod_difference","test_statistic","dmr_pvalue","dmr_qvalue")
    z[paste0(mark,"_",c("ctrl","mut","delta","stat","p","q"))] <- source[fields]
    # 3. Distinguish the archived family across chromosomes from BH
    # over just the autosomes and from Figure 03a gene deduplication.
    selected <- source$dmr_qvalue<q_limit
    q_auto <- rep(NA_real_,nrow(z))
    q_auto[auto] <- p.adjust(source$dmr_pvalue[auto],"BH")
    called <- auto & q_auto<q_limit
    z[[paste0(mark,"_qauto")]] <- q_auto
    rows <- order(source$dmr_qvalue)
    by_name <- rows[!duplicated(z$name[rows])]
    report[[paste(context,mark)]] <- data.frame(context=context_label(context),mark,
      rows_all=nrow(z),rows_auto=sum(auto),rows_X=sum(z$Chromosome=="X"),rows_Y=sum(z$Chromosome=="Y"),
      sig_all_q=sum(selected),sig_auto_reBH=sum(called),frac_auto=100*sum(called)/sum(auto),
      sig_X=sum(selected & z$Chromosome=="X"),sig_Y=sum(selected & z$Chromosome=="Y"),
      annotated_auto=sum(ann$Chromosome %in% autosomes),
      annotated_auto_unique=sum(ann$Chromosome %in% autosomes & !ann$duplicate),
      untested_auto=sum(ann$Chromosome %in% autosomes)-sum(auto),
      dup_coord_rows_annotation=sum(ann$duplicate),dup_coord_rows_dmr=sum(dup),
      sig_auto_in_dup_extra=sum(dup & called),sum_num_contexts_auto=sum(z$num_contexts[auto]),
      genes_dedup_rows=if(context=="genes") length(by_name) else NA,
      genes_dedup_sig=if(context=="genes") sum(selected[by_name]) else NA)
    duplicates[[paste(context,mark)]] <- data.frame(context,mark,
      all_autosomal_q=sum(auto & selected),reBH=sum(called),changed=sum(auto & selected!=called),
      dup_extra_all_q=sum(dup & selected),dup_extra_auto_all_q=sum(dup & auto & selected),
      dup_extra_auto_reBH=sum(dup & called))
  }
  tested[[context]] <- z
  cat(context,nrow(ann),"annotated,",nrow(z),"tested,",sum(dup),"extra coordinate rows\n")
}
print(head(tested$shores[duplicated(tested$shores[keys]),1:8]))
print(head(annotated$cgi[!annotated$cgi$tested,]))
saveRDS(tested,file.path(tables,"tested.rds"))
saveRDS(annotated,file.path(tables,"annotated.rds"))
write_precise(bind_rows(report),file.path(tables,"context_calls.tsv"))
write_precise(bind_rows(duplicates),file.path(tables,"duplicate_rows.tsv"))
inputs <- data.frame(file=files,bytes=file.size(files),
                     sha256=vapply(files,digest::digest,"",file=TRUE,algo="sha256",serialize=FALSE))
write_precise(inputs,file.path(tables,"inputs.tsv"))
cat("Saved",sum(vapply(tested,nrow,0L)),"DMR records and annotation keys in",tables,"\n")
