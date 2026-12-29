# 50_assay_controls/section_50a_control_calls.R
# How often is modification reported on the unmethylated evoC control?
# Unit: one strand position of pUC19 in a control alignment library.
# Inputs: three adult releases, original metrics and control CG BEDs.
# Outputs: 50_assay_controls/tables/{inputs.tsv,library_key.rds,puc19_cg.tsv.gz,
# vendor_sums.tsv}. Working directory: research/R
# Rscript 50_assay_controls/section_50a_control_calls.R

suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
source("shared/precision.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
mariner <- file.path(repos,"mariner_hi-c")
upstream <- file.path(mariner,"biomodal/upstream")
versions <- c(current="duet-1.5.0_evoC_Bap1_run_6bp",earlier_1="run-1",earlier_2="run-2")
fasta <- file.path(mariner,"biomodal/emseq/EM-seq/assets/methylation_controls.fa")
history <- file.path(mariner,"biomodal/non_cg_analysis/comparison")
tables <- "50_assay_controls/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
pd <- reticulate::import("pandas",convert=FALSE)
single <- function(pattern) {
  found <- Sys.glob(pattern)
  if (length(found)!=1) stop(pattern," matched ",length(found)," paths")
  found
}

# 1. Refer to the forward cytosine by its zero-based position. The
# reverse-strand cytosine is recorded one base to its right. Both
# calls are kept, even if their counts differ.
reference <- Biostrings::readDNAStringSet(fasta)[["plasmid_puc19c"]]
dyads <- BiocGenerics::start(Biostrings::matchPattern("CG",reference))-1L
strand_positions <- sort(c(dyads,dyads+1L))
cat(length(reference),"bp,",length(dyads),"CpG pairs and",length(strand_positions),"strand positions\n")
stopifnot(!anyDuplicated(strand_positions))
read_counts <- function(path) {
  d <- data.table::fread(path,header=FALSE,data.table=FALSE)
  z <- d[d$V1=="pUC19",]
  stopifnot(!anyDuplicated(z$V2),all(z$V3==z$V2+1),all(z$V2 %in% strand_positions))
  data.frame(pos=z$V2,n=z$V5+z$V6,calls=z$V5)
}

# 2. In one library the three reports must use exactly the same
# strand sites and coverage. Total modC includes an unresolved class.
# A typed sum used in 47 is therefore smaller than or equal to modC.
control_positions <- function(files) {
  m <- read_counts(files["mc"])
  h <- read_counts(files["hmc"])
  total <- read_counts(files["modc"])
  if (!identical(m[1:2],h[1:2]) || !identical(m[1:2],total[1:2])) stop(files["mc"]," denominator mismatch")
  calls <- data.frame(puc19_pos0=m$pos,denominator=m$n,mc=m$calls,hmc=h$calls,modc=total$calls)
  calls$uncertain <- calls$modc-calls$mc-calls$hmc
  stopifnot(all(calls$uncertain>=0),all(calls$modc<=calls$denominator))
  calls
}

# 3. The earlier runs cover a subset of sample names. Record release
# explicitly so repeated runs cannot be counted as new pools.
marks <- c("mc","hmc","modc")
sources <- c(fasta,file.path(history,c("atlas_comparison.py","comparison.txt","conversion_confound.png")))
profiles <- library_key <- list()
for (label in names(versions)) {
  root <- file.path(upstream,versions[[label]])
  report <- single(file.path(root,"reports","*Summary.csv"))
  meta <- reticulate::py_to_r(pd$read_csv(report))
  if (!"batch" %in% names(meta)) meta$batch <- "earlier"
  meta$batch <- as.character(meta$batch)
  sources <- c(sources,report)
  for (i in seq_len(nrow(meta))) {
    id <- meta$sample_id[i]
    files <- setNames(vapply(marks,function(mark) single(file.path(root,"controls/modc_quantification",
                              paste0(id,".*CG.",mark,"_bismark.bed.gz"))),""),marks)
    bam <- single(file.path(root,"controls/bams",paste0(id,".*.bam")))
    sources <- c(sources,files,bam)
    name <- paste(label,id)
    d <- control_positions(files)
    profiles[[name]] <- data.frame(d,sample_id=id,condition=meta$condition[i],release=label)
    library_key[[name]] <- data.frame(meta[i,c("sample_id","condition","batch","sex",
      "modality_summary_chg_autosomes_modc","modality_summary_chh_autosomes_modc",
      paste0("dqs_puc19_",marks,"_specificity"))],release=label,
      file=substring(bam,nchar(repos)+2))
    if (length(profiles)==1) print(head(d))
  }
}
sites <- bind_rows(profiles)
libraries <- bind_rows(library_key)
stopifnot(!anyDuplicated(libraries[c("release","sample_id")]))
sums <- sites %>% group_by(release,sample_id,condition) %>%
  summarise(positions=n(),across(c(denominator,mc,hmc,modc,uncertain),sum),.groups="drop")
print(sums)
inventory <- data.frame(path_under_repos=substring(unname(sources),nchar(repos)+2),
             sha256=unname(vapply(sources,function(path) digest::digest(file=path,algo="sha256"),"")))
write_precise(inventory,file.path(tables,"inputs.tsv"))
saveRDS(list(samples=libraries,positions=strand_positions,plus=dyads,bases=length(reference)),
        file.path(tables,"library_key.rds"))
write_precise(sites,file.path(tables,"puc19_cg.tsv.gz"))
write_precise(sums,file.path(tables,"vendor_sums.tsv"))
cat("Saved",nrow(sites),"strand counts for",nrow(libraries),"library releases in",tables,"\n")
