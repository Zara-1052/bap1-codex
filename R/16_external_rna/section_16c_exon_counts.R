# 16_external_rna/section_16c_exon_counts.R
# How do strand preferences differ between FANS and sync-TRAP knockdown assays?
# Unit    One uniquely aligned paired fragment, within one run
# Inputs  16a manifests and retained STAR per-gene counts, logs and QC markers
# Outputs 16_external_rna/tables/star_counts_*, public_alignment_qc.tsv, orientation.tsv
# From research/R in cleave run   Rscript 16_external_rna/section_16c_exon_counts.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_alignments.R")
out <- "16_external_rna/tables"
stages <- "16_external_rna/stages"
source_data <- "../investigations/perturbation_rna/results"
index <- "/data2/rs_256/rnaseq/mouse/index"
manifest <- bind_rows(lapply(c("sample_manifest.tsv","sample_manifest_background.tsv"),
                function(file) read.delim(file.path(out,file),quote = "",check.names = FALSE)))
available <- read.delim(file.path(out,"retained_alignments.tsv"))
included <- semi_join(manifest,filter(available,complete),by = "run_accession")
missing <- anti_join(manifest,included,by = "run_accession")
print(count(included,assay,condition))
print(count(missing,assay,condition))

# 16c.1  Reconcile one count file with its original logs and manifest
# Archive decoding and mapping cannot be repeated from the released FASTQs.
# Where recorded, Q30 base counts allow an independent ratio check. For the
# earliest libraries only a rounded ratio was retained.
read_run <- function(row,subdir = "star") {
  folder <- file.path(source_data,subdir,row$run_accession)
  marker <- jsonlite::fromJSON(file.path(folder,"complete.json"),simplifyVector = FALSE)
  stopifnot(marker$accession == row$run_accession)
  hashes <- verify_files(folder,marker$sha256)
  counts <- star_measurements(folder,row$spots)
  recorded <- unlist(marker$star_stats)
  stopifnot(identical(counts$log,recorded),all(counts$assigned == unlist(marker[names(counts$assigned)])))
  command <- grep("^STAR --runThreadN",readLines(file.path(folder,"Log.out")),value = TRUE)
  clip <- if (row$assay == "FANS") 0L else 5L
  stopifnot(length(command) == 1L,grepl(paste("--genomeDir",index),command,fixed = TRUE),
            grepl(paste("--clip5pNbases",clip,clip),command,fixed = TRUE),
            grepl("--quantMode GeneCounts",command,fixed = TRUE))
  qc <- marker$full_qc
  stopifnot(qc$pairs == row$spots,as.double(qc$bases_R1) + qc$bases_R2 == row$bases,
            marker$sample_qc$pairs_checked == 10000L)
  # Later libraries retain consecutive decoded batches. Sum their integer
  # numerators, including varying lengths, before recomputing a Q30 ratio.
  if (length(qc$chunks)) {
    first <- vapply(qc$chunks,function(batch) batch$first,numeric(1))
    last <- vapply(qc$chunks,function(batch) batch$last,numeric(1))
    stopifnot(all(first == c(1,head(last,-1)+1)),tail(last,1) == row$spots)
    for (batch in qc$chunks) stopifnot(batch$archive_md5 == row$archive_md5,
                                        batch$last-batch$first+1 == batch$qc$pairs)
    for (key in c("pairs","bases_R1","bases_R2","q30_bases_R1","q30_bases_R2")) {
      stopifnot(sum(vapply(qc$chunks,function(batch) batch$qc[[key]],numeric(1))) == qc[[key]])
    }
  }
  lengths <- bind_rows(lapply(c("R1","R2"),function(mate) {
    histogram <- unlist(qc[[paste0("lengths_",mate)]])
    length_bp <- as.integer(names(histogram))
    if (length(qc$chunks)) for (size in names(histogram)) {
      observed <- vapply(qc$chunks,function(batch) {
        n <- batch$qc[[paste0("lengths_",mate)]][[size]]
        if (is.null(n)) 0 else n
      },numeric(1))
      stopifnot(sum(observed) == histogram[[size]])
    }
    bases <- qc[[paste0("bases_",mate)]]
    q30 <- qc[[paste0("q30_bases_",mate)]]
    stopifnot(sum(histogram) == row$spots,sum(as.double(histogram)*length_bp) == bases)
    if (!is.null(q30)) stopifnot(abs(q30/bases - qc[[paste0("Q30_",mate)]]) < 1e-14)
    data.frame(run_accession = row$run_accession,mate,length_bp,reads = unname(histogram),
               q30_numerator_saved = !is.null(q30))
  }))
  fields <- c(row[c("run_accession","assay","condition","rep")],list(source = marker$route),
              as.list(counts$log),as.list(counts$assigned),
              list(strand_ratio_R2_to_R1 = counts$assigned["assigned_R2sense"]/counts$assigned["assigned_R1sense"]),
              qc[c("Q30_R1","Q30_R2","bases_R1","bases_R2")])
  list(counts = counts$counts,qc = as.data.frame(fields,check.names = FALSE,row.names = NULL),
       logs = data.frame(run_accession = row$run_accession,subdir,clip,command),
       hashes = hashes,lengths = lengths,diagnostic = counts$diagnostic)
}
one <- read_run(included[1, ])
print(one$diagnostic)
print(one$lengths)

# 16c.2  Four libraries were re-aligned to preserve a BAM for body counting
# These repeats contribute no extra libraries. Compare the complete exon
# matrix between the two STAR runs before using the original.
runs <- c(list(one),lapply(2:nrow(included),function(i) read_run(included[i, ])))
names(runs) <- included$run_accession
repeated <- intersect(names(runs),list.files(file.path(source_data,"star_body_repeat")))
reruns <- lapply(repeated,function(id) {
  second <- read_run(filter(included,run_accession == id),"star_body_repeat")
  if (!identical(second$counts,runs[[id]]$counts)) stop("Changed exon counts in ",id)
  second
})
cat(length(repeated),"BAM re-alignments agree\n")
readr::write_tsv(bind_rows(lapply(c(runs,reruns),"[[","hashes")),file.path(out,"star_hashes.tsv"))
readr::write_tsv(bind_rows(lapply(c(runs,reruns),"[[","logs")),file.path(out,"star_commands.tsv"))
readr::write_tsv(bind_rows(lapply(runs,"[[","lengths")),file.path(out,"read_lengths.tsv"))
qc <- bind_rows(lapply(runs,"[[","qc"))
gene_id <- one$counts$gene_id
stopifnot(all(vapply(runs,function(x) identical(x$counts$gene_id,gene_id),logical(1))))
definitions <- c("unstranded","R1sense","R2sense")
matrices <- lapply(definitions,function(strand) {
  values <- vapply(runs,function(x) x$counts[[strand]],integer(length(gene_id)))
  data.frame(gene_id,values,check.names = FALSE)
})
names(matrices) <- definitions
for (strand in definitions) {
  data.table::fwrite(matrices[[strand]],file.path(out,paste0("star_counts_",strand,".tsv.gz")),
                     sep = "\t",nThread = 1,quote = FALSE)
}

# 16c.3  Infer a single orientation per preparation
# Ratios between the stated ranges are ambiguous. Do not choose between
# columns within a preparation on the basis of the desired response.
orientation <- function(qc) {
  groups <- ifelse(qc$assay == "TRAP_background",paste(qc$assay,qc$condition,sep = "_"),qc$assay)
  bind_rows(lapply(split(qc,groups),function(d) {
    ratio <- d$strand_ratio_R2_to_R1
    column <- if (all(ratio > 3)) 3L else if (all(ratio < 1/3)) 2L else if (all(between(ratio,.5,2))) 1L else {
      print(d[c("run_accession","assay","strand_ratio_R2_to_R1")])
      stop("No common orientation")
    }
    data.frame(assay = groups[match(d$run_accession[1],qc$run_accession)],star_column = column,
               n_samples = nrow(d),strand_ratio_R2_to_R1_min = min(ratio),median = median(ratio),max = max(ratio))
  }))
}
selected <- orientation(qc)
print(selected)
primary <- data.frame(gene_id)
for (i in seq_len(nrow(selected))) {
  samples <- qc$run_accession[qc$assay == selected$assay[i]]
  primary[samples] <- matrices[[selected$star_column[i]]][samples]
}
stopifnot(setequal(names(primary)[-1],qc$run_accession))
data.table::fwrite(primary,file.path(out,"star_counts_primary.tsv.gz"),sep = "\t",quote = FALSE,nThread = 1)
readr::write_tsv(qc,file.path(out,"public_alignment_qc.tsv"))
readr::write_tsv(selected,file.path(out,"orientation.tsv"))

# 16c.4  Freeze earlier populations for the provisional and confirmed checks
# The first provisional model used controls 1-6 because only those were
# available. Later chapters assess what knowing the other six changes.
provisional <- filter(qc,assay == "FANS",condition %in% c("ctrl","etv1"),rep <= 6L)
confirmed <- filter(qc,assay == "FANS")
smoke <- filter(provisional,rep <= 2L)
populations <- list(implementation_check = smoke,fans_provisional = provisional,
                    fans_confirmed = confirmed,TRAP_KD = qc)
for (stage in names(populations)) {
  stage_dir <- file.path(stages,stage)
  dir.create(stage_dir,recursive = TRUE,showWarnings = FALSE)
  stage_qc <- populations[[stage]]
  readr::write_tsv(stage_qc,file.path(stage_dir,"public_alignment_qc.tsv"))
  readr::write_tsv(orientation(stage_qc),file.path(stage_dir,"orientation.tsv"))
  cat(stage,nrow(stage_qc),"libraries saved under",stage_dir,"\n")
}
