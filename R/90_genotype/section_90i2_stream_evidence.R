# 90_genotype/section_90i2_stream_evidence.R
# Which P11/P12 inputs were actually accepted for the historical RNA counts?
# Unit  one source attempt per mate, or one SRA archive per library
# Inputs  original input manifest, status records, transfer and spot logs
# Outputs  90_genotype/tables/{stream_attempts,stream_sources}.tsv
# Working directory  research/R. Rscript 90_genotype/section_90i2_stream_evidence.R

source("90_genotype/rna_words.R")
study <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna"
logs <- file.path(study,"logs")
out <- "90_genotype/tables"
registry <- fread(file.path(study,"results/rna_stream_inputs.tsv"))
status_dir <- file.path(logs,"rna_status")
archives <- readLines(file.path(logs,"rna_sra_stream.log"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# 90i2.1  Keep the failed requests -----------------------------------------
# The first request for each of two mutants failed on S3. For these
# rows the historical tab splitter lost the empty URL fields. A second
# attempt via ENA was short by bytes even where curl_exit read zero.
paths <- list.files(status_dir,"[.]status$",full.names=TRUE,recursive=TRUE)
field <- function(x,name) {
    hit <- x[startsWith(x,paste0(name,"="))]
    if (!length(hit)) return(NA_real_)
    as.numeric(sub("^[^=]*=","",hit))
}
decode_status <- function(path) {
    lines <- readLines(path)
    first <- strsplit(lines[1],"\t",fixed=TRUE)[[1]]
    id <- first[1]
    method <- first[3]
    mate <- as.integer(sub(".*_([12])[.]status$","\\1",path))
    logged <- first[startsWith(first,"zcat_grep")]
    decode <- field(first,"zcat_exit")
    grep_code <- field(first,"grep_exit")
    if (length(logged)) {
        pieces <- strsplit(logged," ",fixed=TRUE)[[1]]
        decode <- as.numeric(pieces[2])
        grep_code <- as.numeric(pieces[3])
    }
    if (method=="sra") decode <- field(first,"fastq_dump_exit")
    data.table(library=id,mate,method,attempt=basename(dirname(path)),
         curl=field(first,"curl_exit"),decode,grep_code,
         bytes=field(first,if (method=="sra") "sra_bytes" else "bytes"),
         logged_expectation=field(first,"expected"),failed=any(startsWith(lines,"FAIL")),
         companion=any(first=="interleaved_in_mate1_file"))
}
attempts <- rbindlist(lapply(paths,decode_status))
attempts[registry,on=.(library=name),`:=`(accession=i.accession,pairs=i.read_pairs,
                         expected1=i.size1,expected2=i.size2,registered_source=i.source)]
attempts[,expected:=fifelse(mate==1,expected1,expected2)]
attempts[method!=registered_source,expected:=NA_real_]

# 90i2.2  The two replacements used interleaved archive streams -------------
# The spot count in the completion log is the number of original pairs.
# Store the extra empty-mate marker separately from a successful stream.
accepted_sra <- attempts[method=="sra" & !companion]
for (i in seq_len(nrow(accepted_sra))) {
    id <- accepted_sra$library[i]
    acc <- accepted_sra$accession[i]
    full <- grep(paste0(id," ",acc," expected bytes"),archives,value=TRUE)
    done <- grep(paste0("^Written .*",acc,"[.]sra$"),archives,value=TRUE)
    stopifnot(length(full)==1L,length(done)==1L)
    attempts[library==id & method=="sra" & !companion,
             `:=`(expected=as.numeric(sub(".* ","",full)),spots=as.numeric(strsplit(done," ")[[1]][2]))]
}
attempts[method=="local",expected:=file.size(file.path("/data2/rs_256/rnaseq/mouse/fastqs",
                                                      paste0(library,"_",mate,".fastq.gz")))]
attempts[,stream_ok:=!companion & !failed & !is.na(expected) & bytes==expected &
              decode==0 & grep_code %in% 0:1 & (method!="sra" | spots==pairs)]
print(attempts[failed==TRUE,.(library,mate,method,curl,decode,bytes,logged_expectation)])
print(attempts[method=="sra",.(library,mate,bytes,spots,pairs,companion,stream_ok)])

# 90i2.3  Evaluate the historical support, independently of local availability
accepted <- attempts[stream_ok==TRUE,.(method=method[1],streams=.N,total_bytes=sum(bytes),
                                  paired=identical(sort(mate),1:2)),by=.(library,accession)]
stopifnot(nrow(accepted)==nrow(registry),!anyDuplicated(accepted$library),
          all(accepted$paired | (accepted$method=="sra" & accepted$streams==1L)))
print(accepted[,.(libraries=.N,bytes=sum(total_bytes)),by=method])
write_precise(attempts,file.path(out,"stream_attempts.tsv"))
write_precise(accepted,file.path(out,"stream_sources.tsv"))
cat("Saved historical RNA evidence under",out,"\n")
