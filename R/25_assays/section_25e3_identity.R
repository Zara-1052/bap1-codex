# 25_assays/section_25e3_identity.R
# Which laboratory alignment log is consistent with each public adult me3 library?
# Unit: one submitted H3K27me3 library and its candidate archived lab runs.
# Inputs: 20a metadata, original lab and retained unsplit realignment logs,
# fastp reports and the two retained sets of paired-fragment Parquets.
# Outputs: tables/routes/ candidate matrix, matches and QC file identities.
# Working directory: research/R
# Rscript 25_assays/section_25e3_identity.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/formats.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
out <- "25_assays/tables/routes"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
lab <- "/data/rs_256/workdir/logs"
scratch <- file.path(work,"scratch/opus/other_assays/align")
metadata <- fread("20_fragments/tables/public_metadata.tsv",integer64="double",
                  colClasses=list(character="collection_date"))
public <- metadata[startsWith(public_name,"H3K27me3Late")]
tolerance <- .03

# 25e3.1  Read alignment counts before interpreting the labels ----
# The public reprocessing used paired fastp and the laboratory used a
# different trim. Compare concordant counts divided by each run's own
# input depth. A close numerical match supports but cannot prove identity.
parse_bowtie <- function(path) {
  lines <- trimws(readLines(path))
  number <- function(pattern) {
    hits <- grep(pattern,lines,value=TRUE)
    if (length(hits)!=1L) stop("Expected one ",pattern," in ",path)
    as.numeric(sub("[ %].*","",hits))
  }
  input <- number("reads; of these")
  single <- number("aligned concordantly exactly 1 time")
  multi <- number("aligned concordantly >1 times")
  data.table(input=input,once=single/input,multi=multi/input,overall=number("overall alignment rate"),
             proper=single+multi)
}
possible <- list.files(lab,pattern="^(240103_index_[5-8]_|240725-index-|250401_index_[5-8]_|230927_i_[56]_).*H3K27me3.*bowtie2$")
lab_logs <- rbindlist(lapply(possible,function(name)
  cbind(lab_library=sub(".bowtie2$","",name),parse_bowtie(file.path(lab,name)))))
stopifnot(nrow(lab_logs)==14L,nrow(public)==8L)

# The date and index identify the expected labels. Keep all 14 laboratory
# candidates even if their genotype or date differs. The historical 3%
# threshold was chosen after the overall depths had been inspected.
expected <- c(Ctrl1="240103_index_5_",Mut1="240103_index_6_",Ctrl2="240725-index-9-",
              Mut2="240725-index-10-",Ctrl3="250401_index_5_",Mut3="250401_index_6_",
              Ctrl4="250401_index_7_",Mut4="250401_index_8_")
comparisons <- closest <- qc <- list()
for (i in seq_len(nrow(public))) {
  s <- public[i]
  run <- s$run_accession
  sample <- s$public_name
  label <- sub("H3K27me3Late","",sample)
  candidate <- lab_logs[startsWith(lab_library,expected[label])]
  stopifnot(nrow(candidate)==1L)
  log <- parse_bowtie(file.path(scratch,run,"bowtie2.log"))
  trim <- jsonlite::fromJSON(file.path(scratch,run,"fastp.json"))$summary
  stopifnot(trim$before_filtering$total_reads==2*s$spots,trim$before_filtering$total_bases==s$bases,
            trim$after_filtering$total_reads==2*log$input)
  all <- copy(lab_logs)
  all[,fraction:=input/s$spots]
  all[,near:=fraction>=1-tolerance & fraction<=1]
  all[,discrepancy:=abs(once-log$once)]
  best <- all[near==TRUE][order(discrepancy,lab_library)][1]
  comparisons[[run]] <- cbind(public_name=sample,srr=run,all)
  closest[[run]] <- data.table(public_name=sample,srr=run,lab_library=candidate$lab_library,
     public_spots=s$spots,lab_input_pairs=candidate$input,new_input_pairs=log$input,
     lab_conc_once=candidate$once,new_conc_once=log$once,
     lab_conc_multi=candidate$multi,new_conc_multi=log$multi,
     lab_overall=candidate$overall,new_overall=log$overall,
     n_candidates_within_3pct=sum(all$near),closest_lab_library=best$lab_library,
     assigned_is_closest=best$lab_library==candidate$lab_library,
     lab_input_over_public_spots=candidate$input/s$spots)

  # 25e3.2  Recover the paired library facts supported by the retained files ----
  # Concordant mate depth is independent of the number of autosomal
  # fragments. Archived autosomal records cannot verify chrX and chrY
  # separately. “other” includes every nonautosomal contig.
  files <- file.path(work,"retained",c("polycomb/fragments","opus/fragments_me3_adult"),paste0(run,".parquet"))
  digest <- vapply(files,function(path)digest::digest(file=path,algo="sha256"),"")
  d <- as.data.table(read_parquet(files[1L],c("ch","span","mapq")))
  stopifnot(length(unique(digest))==1L,all(d$ch %in% 1:19))
  qc[[run]] <- data.table(accession=run,label=sample,raw_pairs=s$spots,
     fastp_pairs=trim$after_filtering$total_reads/2,all_pairs=log$input,proper=log$proper,
     autosomes=nrow(d),mapq30=sum(d$mapq>=30L),other=log$proper-nrow(d),
     median_length=median(d$span),sha256=unname(digest[1]),copies=length(digest))
  rm(d)
  gc()
}
identity <- rbindlist(closest)
print(identity[,.(public_name,n_candidates_within_3pct,assigned_is_closest,lab_input_over_public_spots)])
write_precise(rbindlist(comparisons),file.path(out,"candidate_logs.tsv"))
write_precise(identity,file.path(out,"me3_identity.tsv"))
write_precise(rbindlist(qc),file.path(out,"public_alignment_qc.tsv"))
cat("Saved laboratory-log candidates and fragment identities in",out,"\n")
