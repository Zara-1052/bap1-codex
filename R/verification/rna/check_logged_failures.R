# Rscript verification/rna/check_logged_failures.R from research/R in cleave
# Reproduce failed assertions from retained measurements. Original
# text, feature counts and source indices require exact agreement.
suppressPackageStartupMessages(library(dplyr))
source("verification/core/compare.R")
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
source <- "../investigations"
evidence <- "verification/rna"
checks <- list()
log_has <- function(name,token,n=1L) {
  lines <- readLines(file.path(source,name),warn=FALSE)
  count <- sum(grepl(token,lines,fixed=TRUE))
  if (count!=n) stop(name," expected ",n," entries matching ",token," and found ",count)
}

# 1. The early equality assertion on the long-associated Dnmt3a
# junction is stronger than the final exclusion of the short forms.
input <- "12_splicing/historical"
rna <- file.path(source,"rna/tables")
log_has("rna/logs/dnmt3a_isoform_junctions.log","assert juncs[diagnostic_long] == set(long)")
annotation <- read_tsv(file.path(rna,"dnmt3a_transcript_annotation.tsv"))
for (name in c("long_full_length","short_full_length","complete_start_stop"))
  annotation[[name]] <- as.logical(annotation[[name]])
edges <- read_tsv(file.path(rna,"dnmt3a_junction_annotation.tsv"))
target <- filter(edges,as.logical(diagnostic_long) | as.logical(diagnostic_short))
records <- bind_rows(lapply(1:2,function(i) {
  group <- ifelse(as.logical(target$diagnostic_long[i]),"long","short")
  ids <- strsplit(target$transcript_ids[i],",",fixed=TRUE)[[1]]
  data.frame(family=group,chrom=target$chrom[i],intron_start=target$intron_start[i],
             intron_end=target$intron_end[i],annotation[match(ids,annotation$transcript_id),])
}))
checks$members <- compare_tables(read.delim(file.path(input,"junction_members.tsv")),records,
      "transcript membership",c("family","transcript_id"))
calls <- read.delim(file.path(input,"junction_rules.tsv"))
stopifnot(all(calls$family_supported),!calls$exact[calls$family=="long"],
    calls$exact[calls$family=="short"],calls$extra[calls$family=="long"]==1L)
previous <- read_tsv(file.path(rna,"dnmt3a_isoform_junctions_per_sample.tsv")) %>%
  transmute(sample,condition,long_associated=long_diagnostic_BAM_fragments,
          strict_long_set=strict_long_BAM_fragments,short_associated=short_diagnostic_BAM_fragments,
          strict_short_set=strict_short_BAM_fragments)
checks$reads <- compare_tables(read.delim(file.path(input,"junction_support.tsv")),previous,
       "junction fragments","sample")

# 2. Compare all genes to the released expression matrices. A
# completely missing vector is distinct from an observed zero.
log_has("perturbation_rna/logs/sample_scores.log","assert counts.notna().all().all()",2L)
calls <- read.delim("14_perturbations/historical/library_missing.tsv.gz")
reference <- read_tsv(file.path(source,"perturbation_rna/results/bap1_effects.tsv.gz"))
for (stage in c("adult","p12")) {
  part <- calls[calls$stage==stage,]
  q <- reference[reference$stage==stage,]
  key <- if (stage=="adult") "adult_te_genes.tsv" else "salmon_p12_adjusted_normalized_counts.tsv"
  table <- read_tsv(file.path(rna,key))
  fields <- if (stage=="adult") grep("^normalized_",names(table)) else 2:ncol(table)
  present <- ncol(table[fields])-rowSums(is.na(table[fields]))
  id <- sub("[.].*$","",table$gene_id)
  include <- with(q,chrom %in% paste0("chr",1:19) & is.finite(bap1) & is.finite(baseline) & baseline>=10)
  good <- data.frame(stage,gid=id,present,total=length(fields),missing_all=present==0,
     missing_part=present>0 & present<length(fields),candidate=id %in% q$gid[include],
     retained=present==length(fields))
  stopifnot(all(good$retained[good$candidate]),all(q$gid[include] %in% good$gid))
  checks[[stage]] <- compare_tables(part,good,paste("library availability",stage),"gid")
}

# 3. Compare the literal original list of changed regional prefixes
# before and after retaining donor names. Independently check the
# barcode and metadata inputs before using the row correspondence.
input <- "15_cell_identity/historical"
prefixes <- read.delim(file.path(input,"prefixes.tsv"))
libraries <- read.delim(file.path(input,"library_names.tsv"))
rules <- read.delim(file.path(input,"barcode_rules.tsv"))
folder <- file.path(source,"cell_identity/logs")
log_has("cell_identity/logs/sum_first.log","set(keys)==set(m.index)")
log_has("cell_identity/logs/sum_second.log","assert len({p for p,q in a})==len(a)==len({q for p,q in a})")
check_mapping <- function(x,record) {
  lines <- readLines(file.path(folder,record),warn=FALSE)
  changed <- x[x$geo!=x$author,]
  printed <- grep("^region remaps",lines,value=TRUE)
  entries <- regmatches(printed,gregexpr("[(][^)]+[)]",printed))[[1]]
  actual <- with(changed,sprintf("('%s', '%s', %d)",geo,author,n))
  stopifnot(identical(sort(actual),sort(entries)))
  data.frame(record,changed=nrow(changed),nuclei=sum(changed$n))
}
print(check_mapping(prefixes,"sum_second.log"))
print(check_mapping(libraries,"sum.log"))
geo <- readLines(file.path(work,"scratch/cell_identity/cb_adult_mouse_barcodes.txt"))
author <- data.table::fread(file.path(work,"downloads/cell_identity/cluster_metadata.csv"),select=1)[[1]]
stopifnot(length(geo)==length(author),!anyDuplicated(geo),!anyDuplicated(author),
    !rules$equal_as_sets,!rules$unique_region_map,rules$unique_library_map,
    rules$changed==sum(geo!=author),rules$changed==length(setdiff(geo,author)),
    all(sub("^[^_]*_","",geo)==sub("^[^_]*_","",author)))
checks$keys <- compare_tables(libraries,read.delim("15_cell_identity/tables/atlas_library_key.tsv"),
                             "donor-aware barcodes",c("geo","author"))

# 4. The state-mixture log includes the original delta_check.py.
# Check all eight before/after tables directly and compare the two
# printed rows to the separately reconstructed Boolean error in 61ah2.
record <- readLines(file.path(source,"state_mixture/logs/sparse_summary.log"))
before <- file.path(work,"scratch/state_mixture/before_fix")
after <- file.path(source,"state_mixture/results")
files <- list.files(before,pattern="^opposite.*tsv")
stopifnot(length(files)==8L)
comparison <- lapply(files,function(name) {
  a <- read_tsv(file.path(before,name))
  b <- read_tsv(file.path(after,name))
  changed <- which(!vapply(names(a),function(f) identical(a[[f]],b[[f]]),TRUE))
  stopifnot(identical(names(a),names(b)),nrow(a)==nrow(b))
  if (length(changed)) {
     stopifnot(identical(name,"opposite_reference.tsv"),length(changed)==1L,
               names(a)[changed]=="n_earlier_opposed")
     rows <- which(a[[changed]]!=b[[changed]])
     expected <- read.delim("61_state_mixture/historical/changed_opposition.tsv",colClasses=c(ref="character"))
     old <- a[rows,c("mode","split","distal","disjoint","ref","n_earlier_opposed")]
     old$corrected <- b[[changed]][rows]
     for (field in c("distal","disjoint")) old[[field]] <- as.logical(old[[field]])
     stopifnot(all(old==expected),identical(rows-1L,c(21L,69L)),all(b[[changed]][rows]==8))
  } else {
    rows <- integer()
    stopifnot(paste(name,nrow(a),"identical table") %in% record)
  }
  data.frame(file=name,rows=nrow(a),changed_columns=length(changed),changed_rows=length(rows))
})
delta <- bind_rows(comparison)
stopifnot(sum(delta$changed_columns)==1L,sum(delta$changed_rows)==2L)
write_precise(delta,file.path(evidence,"61ah2_log.tsv"))
save_comparison(bind_rows(checks),file.path(evidence,"logged_failures.tsv"))
