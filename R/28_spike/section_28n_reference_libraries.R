# 28_spike/section_28n_reference_libraries.R
# Which libraries tested whether a non-mouse read fraction could
# calibrate the total amount of H2AK119ub per reaction?
# Unit: one registered library and its historical 4-million-pair head.
# Inputs: 20a public registrations, local alignment receipts, and SRA
# metadata for the three expansion libraries without submitter URLs.
# Outputs: tables/input/ pilot and expansion rosters, read counts,
# flowcell labels and identities of every available BAM.
# Working directory: research/R
# Rscript 28_spike/section_28n_reference_libraries.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
raw <- file.path(work,"scratch/opus/spike")
out <- "28_spike/tables/input"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
first_n <- 4000000L
meta <- fread("20_fragments/tables/public_metadata.tsv",na.strings=c("","NA"),
              colClasses=list(character="collection_date"))

# 28n.1  Select one same-date pilot, then expand two marks ----
# The pilot used the six adult libraries for three marks on Jan 3.
# Its H2AK119ub pair was carried into the twelve-library comparison.
# The eight additional H3K27me1 libraries have different dates.
registered <- meta[grepl("^H(2AK119ub|3K27(ac|me3|me1))Late(Ctrl|Mut)[0-9]+$",public_name),
       .(library=public_name,run=run_accession,collection_date,sex,spots,
         url_R1=url1,url_R2=url2,md5_R1=md51,md5_R2=md52)]
registered[,mark:=sub("Late(Ctrl|Mut)[0-9]+$","",library)]
registered[,genotype:=ifelse(grepl("Mut",library),"mut","ctrl")]
registered[,pilot:=collection_date=="2024-01-03" & mark %in% c("H2AK119ub","H3K27ac","H3K27me3")]
registered[,expansion:=mark %in% c("H2AK119ub","H3K27me1")]
write_precise(registered,file.path(out,"eligibility.tsv"))
included <- registered[pilot | expansion]
stopifnot(!anyDuplicated(included$run),!anyDuplicated(included$library),all(included$spots>=first_n),
          all(is.na(included$url_R1)==is.na(included$url_R2)))
print(included[, .N,by=.(mark,pilot,expansion)])
pilot <- included[pilot==TRUE][order(run)]
expanded <- included[expansion==TRUE][order(library)]
stopifnot(nrow(included)==24L,nrow(pilot)==6L,nrow(expanded)==20L)
columns <- c("library","run","collection_date","sex","spots","url_R1","url_R2","md5_R1","md5_R2")
pilot_plan <- pilot[,..columns]
# Keep the first, incomplete ENA request visible. Its names were not
# accepted as a merged FASTQ pair. The actual run used SRA Normalized.
for (mate in 1:2) {
  url <- paste0("url_R",mate)
  md5 <- paste0("md5_R",mate)
  pilot_plan[is.na(get(url)),(url):=sprintf("https://ftp.sra.ebi.ac.uk/vol1/fastq/%s/%s/%s/%s_%d.fastq.gz",
                  substr(run,1,6),sprintf("%03d",as.integer(substring(run,10))),run,run,mate)]
  pilot_plan[run=="SRR37101567",(md5):="ENA_reformatted"]
}
write_precise(pilot_plan,file.path(out,"pilot_libraries.tsv"))

# 28n.2  Distinguish planned retrieval, successful input and reuse ----
# The archive documents the normalized source for the pilot and
# checksums for the three separate retries. No transfer is made here.
retry <- fread(file.path(raw,"sra_normalized.tsv"),header=FALSE,
               col.names=c("run","sra_url","bytes","sra_md5"))
pilot_sra <- data.table(run="SRR37101567",
    sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR37101567/SRR37101567",
    sra_md5="ce9fe5d1d2b5f7ca9af2f99dae151827")
normalized <- rbind(retry[,!"bytes"],pilot_sra)
# The metadata inquiry included a second endpoint for SRR37101534.
# The launch table used the same ODP route for all normalized objects.
# Keep both paths with the unchanged source MD5.
setnames(normalized,"sra_url","metadata_url")
normalized[,sra_url:=sprintf("https://sra-pub-run-odp.s3.amazonaws.com/sra/%s/%s",run,run)]
normalized[,alternate_host:=metadata_url!=sra_url]
write_precise(normalized,file.path(out,"normalized_routes.tsv"))
expanded[normalized,on="run",c("sra_url","sra_md5"):=list(i.sra_url,i.sra_md5)]
expanded[,route:=fcase(pilot,"pilot_reuse",is.na(url_R1),"sra_normalized",default="s3_submitter")]
expansion <- expanded[,c(columns[1:5],"route",columns[6:9],"sra_url","sra_md5"),with=FALSE]
write_precise(expansion,file.path(out,"expansion_libraries.tsv"))
# The failed first launcher asked awk for fields 13 and 14 of this
# 12-field table. It therefore passed empty strings to the client.
# Replay the field lookup and compare with the retry positions.
requests <- expansion[route=="sra_normalized"]
requested <- function(j) if(j>ncol(requests)) rep("",nrow(requests)) else requests[[j]]
attempts <- data.table(library=requests$library,first_url=requested(13),first_md5=requested(14),
                       retried_url=requested(11),retried_md5=requested(12))
stopifnot(all(attempts$first_url==""),all(nzchar(attempts$retried_md5)))
write_precise(attempts,file.path(out,"route_attempts.tsv"))
included[expanded,on="run",route:=i.route]
included[is.na(route),route:="pilot_only"]
included[,read_source:=ifelse(is.na(url_R1),"sra_normalized","s3_submitter")]
stopifnot(setequal(included[read_source=="sra_normalized",run],normalized$run))
included[,prefix:=first_n]
write_precise(included,file.path(out,"libraries.tsv"))

# 28n.3  Compare the retained pair count to Bowtie's input ----
# Name and count receipts were saved before trimming. They identify
# the vanished FASTQ prefixes but cannot verify every name anew.
# Each denominator uses every fourth *surviving* trimmed pair.
receipts <- alignments <- list()
for (lib in included$library) {
  stem <- file.path(raw,"logs",lib)
  named <- fread(paste0(stem,".pairs.tsv"),header=FALSE,
       col.names=c("library","n_R1","n_R2","pairs_checked","name_mismatches","first_read"))
  counts <- fread(paste0(stem,".counts.tsv"),header=FALSE,
       col.names=c("library","trimmed_pairs","mouse_sub_pairs","candidate_pairs"))
  trim <- grep("^Input Read Pairs:",readLines(paste0(stem,".trimmomatic.log")),value=TRUE)
  fields <- regmatches(trim,gregexpr(": [0-9]+",trim))[[1L]]
  total <- as.integer(sub(": ","",fields))
  stopifnot(length(total)==5L,total[1L]==sum(total[2:5]),total[1L]==first_n,total[2L]==counts$trimmed_pairs)
  stopifnot(named$library==lib,counts$library==lib,named$n_R1==first_n,named$n_R2==first_n,
            named$pairs_checked==first_n,named$name_mismatches==0,
            counts$mouse_sub_pairs==ceiling(counts$trimmed_pairs/4))
  line <- merge(named,counts,by="library")
  line[,c("R1_only","R2_only","dropped"):=list(total[3L],total[4L],total[5L])]
  line[,source:=ifelse(startsWith(first_read,"SRR"),"sra_spot_name","pair_check_first_read")]
  # Four normalized prefixes only retain names like SRR37101567.1.
  # Their first-spot lane cannot be inferred from the assigned sample.
  line[,flowcell_lane:=ifelse(startsWith(first_read,"SRR"),NA_character_,
                         sub("^(([^:]+:){3}[^:]+):.*$","\\1",first_read))]
  receipts[[lib]] <- line
  roles <- c("nonmouse","cand_mm10","mouse_sub","vectors")
  files <- file.path(raw,"bam",paste0(lib,".",roles,".bam"))
  stopifnot(all(file.exists(files)))
  alignments[[lib]] <- data.table(library=lib,role=roles,file=base::basename(files),
        bytes=file.size(files),md5=unname(tools::md5sum(files)))
}
totals <- rbindlist(receipts)
all_files <- rbindlist(alignments)
flowcells <- totals[library %in% expanded$library,.(library,flowcell_lane,source)]
print(flowcells[, .N,by=.(source,flowcell_lane)])
print(totals[,.(input=sum(n_R1),trimmed=sum(trimmed_pairs),candidates=sum(candidate_pairs),
                  sampled=sum(mouse_sub_pairs))])
write_precise(totals,file.path(out,"prefix_receipts.tsv"))
write_precise(flowcells,file.path(out,"flowcells.tsv"))
write_precise(all_files,file.path(out,"alignment_receipts.tsv"))
cat("Saved",nrow(all_files),"BAM identities and the two sample sets in",out,"\n")
