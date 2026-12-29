# 90_genotype/section_90i_rna_reads.R
# Which adult RNA reads contain evidence about the deletion or the transgene?
# Unit  FASTQ record including header and mate number, before trimming
# Inputs  90h probes, recorded input registry and locally available FASTQs
# Outputs  90_genotype/tables/reads/ with candidate records and stream checks
# Working directory  research/R. Rscript 90_genotype/section_90i_rna_reads.R
# EC2. Two concurrent gzip, paste and grep pipelines. No remote retrieval.

source("90_genotype/rna_words.R")
registry <- "../reviews/opus_audit/genotype_sweep_dna_hic_rna/results/rna_stream_inputs.tsv"
probes <- "90_genotype/tables/probes"
out <- "90_genotype/tables/reads"
early <- Sys.getenv("BAP1_EARLY_RNA","")
start_at <- as.integer(Sys.getenv("BAP1_RNA_FIRST_LIBRARY","1"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# 90i.1  Identify local libraries and retain the missing source list --------
# The original P11/P12 requests used eight pairs from the original-file
# bucket and two SRA archives after the ENA streams failed. If those files
# are restored locally, use the same names as the adult FASTQs. The two
# archives can be read as interleaved streams via fastq-dump.
libraries <- fread(registry)
inputs <- melt(libraries,id.vars=c("name","accession","stage","condition","source","read_pairs"),
               measure.vars=list(c("r1","r2"),c("size1","size2")),variable.name="mate",
               value.name=c("original","expected_bytes"),variable.factor=FALSE)
inputs[,mate:=as.integer(mate)]
inputs[,path:=original]
inputs[stage!="adult",path:=if (nzchar(early)) file.path(early,paste0(name,"_",mate,".fastq.gz")) else NA_character_]
inputs[,archive:=FALSE]
if (nzchar(early)) inputs[source=="ena" & file.exists(file.path(early,paste0(accession,".sra"))),
                         `:=`(path=file.path(early,paste0(accession,".sra")),archive=TRUE)]
inputs[,bytes:=file.size(path)]
inputs[,available:=all(!is.na(bytes)),by=name]
inputs[,required:=available & (!archive | mate==1L)]
inputs[,destination:=file.path(out,paste0(name,"_",mate,".tsv"))]
setorder(inputs,name,mate)
if (nrow(inputs[stage=="adult" & !available])) {print(inputs[stage=="adult" & !available]);stop("Missing adult FASTQs")}
print(inputs[, .(libraries=uniqueN(name),mates=.N),by=.(stage,source,available)])
write_precise(inputs,file.path(out,"registry.tsv"))

# 90i.2  Screen the union once, then count the assays separately in R --------
# A FASTQ record consists of four lines. The string matcher returns any
# record containing any exact word. 90j checks the sequence field alone.
probe_files <- file.path(probes,c("bap1_kmers.txt","cre_kmers.txt","cre_probes22.txt"))
probe_set <- unique(unlist(lapply(probe_files,readLines),use.names=FALSE))
patterns <- file.path(out,"screen.txt")
writeLines(probe_set,patterns)
pattern_hash <- digest::digest(file=patterns,algo="sha256")
screen_mate <- function(job) {
    decoder <- if (job$archive)
        "/home/ubuntu/miniconda3/envs/te_analysis/bin/fastq-dump --stdout --split-spot --skip-technical" else
        "gzip -dc"
    if (job$source=="s3" && job$bytes!=job$expected_bytes) stop("File length mismatch ",job$path)
    pipeline <- paste("export LC_ALL=C;",decoder,shQuote(job$path),
          "| paste - - - - | grep -F -f",shQuote(patterns),">",shQuote(job$destination),
          '; printf "%s\\n" "${PIPESTATUS[*]}"')
    status <- system2("bash",c("-c",shQuote(pipeline)),stdout=TRUE)
    if (!status %in% c("0 0 0","0 0 1")) stop(job$path," decoder or match failure ",status)
    reads <- readLines(job$destination)
    if (length(reads)) stopifnot(all(lengths(strsplit(reads,"\t",fixed=TRUE))==4L))
    entry <- data.table(library=job$name,mate=job$mate,bytes=job$bytes,candidates=length(reads),
        pipeline_status=status,probe_sha256=pattern_hash,
        selected_sha256=digest::digest(file=job$destination,algo="sha256"))
    write_precise(entry,paste0(job$destination,".done"))
    entry
}
# An explicit restart is permitted after an interruption. Validate the
# finished prefix against both the probes and every saved candidate file.
resume_mate <- function(job) {
    done <- fread(paste0(job$destination,".done"))
    stopifnot(done$library==job$name,done$mate==job$mate,done$bytes==job$bytes,
              done$pipeline_status %in% c("0 0 0","0 0 1"),done$probe_sha256==pattern_hash,
              done$selected_sha256==digest::digest(file=job$destination,algo="sha256"))
    done
}

# 90i.3  Start with the exceptional control to inspect both mates ----------
ids <- unique(inputs[required==TRUE,name])
ids <- c(intersect("RNAseqLateCtrl6",ids),setdiff(ids,"RNAseqLateCtrl6"))
records <- list()
for (i in seq_along(ids)) {
    tasks <- inputs[name==ids[i] & required==TRUE]
    operation <- if (i<start_at) resume_mate else screen_mate
    cat(format(Sys.time()),i,ids[i],if (i<start_at) "checking" else "decoding","\n")
    result <- parallel::mclapply(seq_len(nrow(tasks)),function(j) operation(tasks[j]),mc.cores=2L)
    if (!all(vapply(result,is.data.frame,TRUE))) {print(result);stop(ids[i]," incomplete")}
    records[[i]] <- rbindlist(result)
    print(records[[i]][,.(library,mate,bytes,candidates,pipeline_status)])
}
write_precise(rbindlist(records),file.path(out,"completed.tsv"))
cat("Saved candidate reads for",length(ids),"libraries under",out,"\n")
