# verification/chromatin/check_27ae.R
# Library, sample, archive, alignment, range and fragment records exact.
# Permit 1e-14 only for fastp fractions serialized after division.
# Working directory: research/R
# Rscript verification/chromatin/check_27ae.R
source("verification/chromatin/compare_tables.R")
source("shared/formats.R")
source("27_esc/paired_alignments.R")
root <- "27_esc/tables"
archive <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/conway")
ref <- "../investigations/polycomb/results"
published <- function(name) fread(file.path(ref,paste0("conway_",name,".tsv")),integer64="double",na.strings=c("","NA"))
read_esc <- function(folder,name) fread(file.path(root,folder,paste0("conway_",name,".tsv")),
                                    integer64="double",na.strings=c("","NA"))
for (k in c("sources","libraries","pairs","reference","full_reference","fly")) {
  key <- switch(k,pairs="contrast",reference="path",full_reference="path",fly="refseq","gsm")
  compare_tables(paste0("27_",k),read_esc("sources",k),published(k),key)
}
all <- read_esc("sources","libraries")
software <- fread(file.path(root,"sources/bowtie_options.tsv"))
tar <- software[local==TRUE]
binary <- file.path(archive,"tools",basename(tar$build))
stopifnot(tar$version=="1.2.3",file.size(binary)==tar$bytes)
if (nzchar(tar$sha256) && !is.na(tar$sha256)) stopifnot(sha_file(binary)==tar$sha256)
rebuilt <- fread(file.path(root,"sources/rebuilt_fly.tsv"))
expected <- published("reference")[organism=="fly"]
expected[,path:=basename(path)]
compare_tables("27_new_fly",rebuilt,expected,"path")
compare_tables("27_pair_probes",read_esc("probe","probe_alignments"),published("probe_alignments"),c("run","species"))
compare_tables("27_mapper_probes",read_esc("probe","full_probe"),published("full_probe"),c("run","first","second"))
split <- fread(file.path(root,"probe/split_vs_complete.tsv"))
compare_tables("27_direct_parser",split[reference!="full",!c("run","reference")],published("parse_check"),"species")
parallel <- fread(file.path(root,"probe/parallel_counts.tsv"))
first <- parallel[reference=="hard",.(species,threads,pairs=spots,n_reported=reported,n_unique=unique,
                                      n_suppressed=suppressed,sha=labels_sha,mate_1_sha,mate_2_sha)]
compare_tables("27_hard_threads",first,published("parallel_check"),c("species","threads"))
other <- rbind(published("parallel_full_2_4_5_6_7"),published("parallel_full_3_8"))
reference <- other[,!"cumulative_max_rss_kib"]
mapped <- parallel[reference=="full",.(species,n_threads=threads,spots,reported,unique,suppressed,labels_sha,sam_sha)]
compare_tables("27_full_threads",mapped,reference,c("species","n_threads"))

# Confirm sampled positions and reported hashes, independently of which
# software generated them. The original SRA and ENA files are absent.
ranges <- read_esc("sampling","ev_ranges")
compare_tables("27_sampled_ranges",ranges,published("ev_ranges"),c("run","stratum","start"))
depth <- read_esc("sampling","ev_integrity")
compare_tables("27_integrity",depth,published("ev_integrity"),"run")
compare_tables("27_trimming",read_esc("sampling","ev_trim"),published("ev_trim"),"run_accession",
               c("fraction_lost","fraction_adapter"),1e-14)
mirror <- all[step==0L]
record <- depth[run==mirror$run_accession]
selected <- data.table(accession=record$run,mate=1:2,selected=record$selected,total=record$raw,
                    md5=strsplit(mirror$fastq_md5,";",fixed=TRUE)[[1L]],sha=c(record$selected_1,record$selected_2))
compare_tables("27_mirror_receipts",selected,published("selection_check"),c("accession","mate"))
probe <- fread(file.path(root,"probe/conway_full_probe.tsv"))
for (name in unique(probe$run)) {
  sample <- ranges[run==name]
  folder <- if (name==mirror$run_accession) "pilot" else "pilot_second"
  fq <- readLines(file.path(root,"probe",folder,"mate1.fq"))
  id <- as.integer(sub("^@([0-9]+)/1$","\\1",fq[seq(1,length(fq),by=4L)]))
  stopifnot(all(id>=sample$start[1L] & id<=sample$end[1L]))
  if (folder=="pilot") stopifnot(identical(id,seq.int(sample$start[1L],length.out=5000L)))
}
# Verify each endpoint, orientation, duplicate and sampling stratum.
totals <- fread(file.path(root,"species/assignment_totals.tsv"))
counts <- rbindlist(list(hard=published("hard_pilot_qc"),full=published("ev_qc")),fill=TRUE,idcol="reference")
columns <- setdiff(names(totals),"assignment")
compare_tables("27_assignments",totals[,..columns],counts[,..columns],c("reference","run"))
compare_tables("27_reference_pairs",read_esc("species","pilot_pairs"),published("pilot_pairs"),"run")
parts <- list()
for (i in seq_len(nrow(totals))) {
  row <- totals[i]
  base <- if(row$reference=="hard") archive else file.path(archive,"full")
  file <- file.path(base,"aligned",paste0(row$run,".parquet"))
  old <- as.data.table(read_parquet(file))
  new <- readRDS(file.path(root,"species",row$reference,paste0(row$gsm,".rds")))
  stopifnot(nrow(old)==nrow(new),all(new$mid==(2*old$left+old$span-1L)%/%2L))
  field <- rbindlist(lapply(names(old),function(key) {
    diff <- which(is.na(new[[key]]) | is.na(old[[key]]) | new[[key]]!=old[[key]])
    data.table(reference=row$reference,run=row$run,field=key,n=nrow(old),
        differences=length(diff),first=diff[1L])
  }))
  parts[[i]] <- field
}
details <- rbindlist(parts)
fwrite(details,"verification/chromatin/27_fragment_fields.tsv",sep="\t")
stopifnot(all(details$differences==0L))
cat("All",sum(details$n),"fragment fields exact. Only SRR14552224 has the two complete species streams.\n")
cat("The two 5000-pair probes ran from retained FASTQs, no full-depth raw inputs were available.\n")
