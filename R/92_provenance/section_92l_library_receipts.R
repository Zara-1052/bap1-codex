# 92_provenance/section_92l_library_receipts.R
# Which libraries have independent support for their genotype, date and sex labels?
# Unit  public archive accession or laboratory BAM in a fragment job list
# Inputs  20a sample identities, retained receipt JSON, fragment files, BAM headers and indexes
# Outputs  92_provenance/tables/routes/{public_receipts,bam_headers,me3_copies}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92l_library_receipts.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/formats.R")
source("shared/precision.R")
meta <- fread("20_fragments/tables/public_metadata.tsv",colClasses=list(character="collection_date"))
records <- "../investigations/fragments/results"
retained <- "/data2/codex/work/retained"
jobs <- file.path(retained,"opus/fragments",c("jobs.txt","jobs2.txt"))
sam <- "/data2/codex/work/environments/mariner_env/bin/samtools"
out <- "92_provenance/tables/routes"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
threshold <- .08

# 92l.1  Identify public files from the original completion records --------
# The ratio used here counts proper pairs. An arbitrary 0.08 threshold
# is a diagnostic, not a reason to relabel any library. Public fields
# describe the submitted sample. Read and trimming fields are supplied.
selected <- meta[grepl("^(H2AK119ubLate|H3K27acLate|H3K27me1Late|H3K4me3)",public_name)]
receipt <- function(info) {
    id <- info$run_accession
    file <- file.path(retained,"fragments",paste0(id,".parquet"))
    status <- file.path(records,paste0(id,"_complete.json"))
    if (!file.exists(status)) return(data.table(run=id,label=info$public_name,receipt="missing"))
    completed <- jsonlite::read_json(status)
    trim <- jsonlite::read_json(file.path(records,paste0(id,"_trim.json")))
    before <- trim$summary$before_filtering
    digest <- if (file.exists(file)) digest::digest(file=file,algo="sha256") else NA_character_
    ratio <- completed$sex_y/completed$sex_x
    data.table(run=id,label=info$public_name,receipt_label_ok=completed$label==info$public_name,
      date=info$collection_date,meta_sex=info$sex,route=completed$source,
      parquet_sha256_matches_receipt=digest==completed$sha256,observed_hash=digest,receipt_hash=completed$sha256,
      raw_pairs=completed$raw_pairs,proper_frac=completed$proper/completed$all_pairs,
      autosomal_proper=completed$autosomes,mapq30_frac=completed$mapq30/completed$autosomes,
      median_span=completed$median_length,fastp_q30=before$q30_rate,fastp_read1_len=before$read1_mean_length,
      fastp_dup_rate=trim$duplication$rate,chrY_over_chrX=ratio,
      sex_call=ifelse(ratio>threshold,"male","female"))
}
public <- rbindlist(lapply(seq_len(nrow(selected)),function(i) receipt(selected[i])),fill=TRUE)
public[,sex_ok:=sex_call==meta_sex]
print(public[,.(libraries=.N,hash_matches=sum(parquet_sha256_matches_receipt),
                      label_matches=sum(receipt_label_ok),agreement=sum(sex_ok)),by=route])
print(public[sex_ok==FALSE,.(run,label,chrY_over_chrX,sex_call,meta_sex)])
write_precise(public,file.path(out,"public_receipts.tsv"))

# 92l.2  Look past library filenames to the aligner command ----------------
# Compare bam, FASTQ and task labels literally. The BAM ratio uses
# mapped records in the index, which need not match the pair count ratio.
registry <- rbindlist(lapply(jobs,function(f) fread(f,header=FALSE,col.names=c("bam","fragment"))))
registry[,out:=sub("[.]parquet$","",fragment)]
extract <- function(pattern,line) {
    at <- regexpr(pattern,line,perl=TRUE)
    if (at<0) NA_character_ else regmatches(line,at)
}
header <- function(info) {
    lines <- system2(sam,c("view","-H",shQuote(info$bam)),stdout=TRUE)
    pg <- grep("^@PG.*bowtie2",lines,value=TRUE)
    first <- if (length(pg)) pg[1] else ""
    read <- basename(extract("(?<=-1 )\\S+",first))
    reference <- extract("(?<=-x )\\S+",first)
    pattern <- "(ctrl|mut)_[0-9]"
    labels <- c(basename(info$bam),read,info$out)
    indices <- system2(sam,c("idxstats",shQuote(info$bam)),stdout=TRUE)
    index <- fread(text=paste(indices,collapse="\n"),header=FALSE)
    ratio <- index[V1=="chrY",V3]/index[V1=="chrX",V3]
    data.table(out=info$out,bam=info$bam,reference=reference,fastq1=read,
       proper_pair_filter_f3=any(grepl("-f 3",lines,fixed=TRUE)),
       genotype_consistent=length(unique(grepl("mut",labels,ignore.case=TRUE)))==1L,
       replicate_consistent=extract(pattern,labels[1])==extract(pattern,labels[2]),
       chrY_over_chrX=ratio,sex_call=ifelse(ratio>threshold,"male","female"))
}
bam <- rbindlist(lapply(seq_len(nrow(registry)),function(i) header(registry[i])))
index <- match(bam$out,meta$public_name)
bam[,`:=`(meta_sex=ifelse(is.na(index),"not public",meta$sex[index]),
         meta_date=ifelse(is.na(index),"not public",meta$collection_date[index]))]
bam[,sex_ok:=ifelse(meta_sex=="not public",NA,sex_call==meta_sex)]
print(bam[,.(libraries=.N,labels=sum(genotype_consistent),no_replicate=sum(is.na(replicate_consistent)),
             conflicts=sum(sex_ok==FALSE,na.rm=TRUE)),by=reference])
write_precise(bam,file.path(out,"bam_headers.tsv"))

# 92l.3  Test identity before counting a second archive as extra evidence --
pq <- reticulate::import("pyarrow.parquet",convert=FALSE)
files <- list.files(file.path(retained,"opus/fragments_me3_adult"),"[.]parquet$",full.names=TRUE)
copies <- rbindlist(lapply(files,function(file) {
    other <- file.path(retained,"polycomb/fragments",basename(file))
    observed <- digest::digest(file=file,algo="sha256")
    previous <- if (file.exists(other)) digest::digest(file=other,algo="sha256") else NA_character_
    data.table(file,polycomb_copy=other,exists=file.exists(other),identical_sha256=observed==previous,
         sha256=observed,rows=reticulate::py_to_r(pq$read_metadata(file)$num_rows))
}))
print(copies[,.(records=.N,identical=sum(identical_sha256))])
write_precise(copies,file.path(out,"me3_copies.tsv"))
cat("Saved",nrow(public),"public and",nrow(bam),"laboratory identity checks under",out,"\n")
