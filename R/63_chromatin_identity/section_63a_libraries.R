# 63_chromatin_identity/section_63a_libraries.R
# Which chromatin preparations have alignments, normalized tracks or only reads?
# Unit    One source per library, including separate tracks for calibration.
# Inputs  Indexed laboratory files, 20a local BAM labels and archived 260812 paths when reads are absent.
# Outputs 63_chromatin_identity/tables/libraries.tsv, availability.tsv, track_exclusions.tsv.
# From research/R run   Rscript 63_chromatin_identity/section_63a_libraries.R

source("shared/precision.R")
out <- "63_chromatin_identity/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
local_data <- Sys.getenv("LAB_ROOT","/data/rs_256")
sorted_bams <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/aligned.aug10/sorted")
normalization <- Sys.getenv("BAP1_NORM","/media/rs_256/normalization")
fastq <- Sys.getenv("BAP1_260812","/data/fastq")
old_jobs <- "../reviews/opus_audit/genotype_sweep_chromatin/fastq_jobs.tsv"
source_bams <- read.delim("20_fragments/tables/local_bams.tsv")
data.table::setDTthreads(1L)
files <- function(dir,pattern) sort(Sys.glob(file.path(dir,pattern)),method="radix")
capture <- function(path,pattern) {
  pieces <- regmatches(path,regexec(pattern,path,perl=TRUE))[[1]]
  if (!length(pieces)) stop("Cannot parse ",path)
  pieces[-1L]
}
record <- function(id,mark,stage,label,rep,batch,path,source="bam",role="primary") {
  data.frame(library=id,mark=mark,stage=stage,label=label,rep=as.integer(rep),
             batch=batch,source=source,role=role,path=path,row.names=NULL)
}

# 1. Select one indexed alignment per preparation. Adult H2A.Z labels
# come from the sequencer key used in 21a. Early libraries follow filenames.
atac <- files(file.path(local_data,"atac_workdir/aligned.aug10"),
              "251126_ATAC_adult*/sorted_ATAC*_aligned_reads.bam")
atac <- do.call(rbind,lapply(atac,function(path) {
  m <- capture(path,"sorted_ATAC(ctrl|mut)([0-9])_")
  record(paste0("ATAC_",m[1],m[2]),"ATAC","adult",m[1],m[2],"251126_dir",path)
}))
adult <- subset(source_bams,startsWith(sample,"variant_"))
variants <- record(paste0(adult$assay,"_adult_",adult$gt,adult$rep),adult$assay,"adult",
                   adult$gt,adult$rep,adult$flowcell_lane,adult$bam)
early_path <- file.path(local_data,"workdir/aligned.aug10")
early <- sort(c(files(early_path,"H2AZ_ctrl_early_sorted_2/sorted/sorted/sorted_H2AZ*_early_aligned_reads.bam"),
                files(early_path,"H2AZ_mut_early_sorted_2/sorted/sorted_H2AZ*_early_aligned_reads.bam")),method="radix")
early <- do.call(rbind,lapply(early,function(path) {
  m <- capture(path,"sorted_(H2AZ|H2AZac|H2AZub)_(ctrl|mut)_([0-9])_early")
  record(paste0(m[1],"_early_",m[2],m[3]),m[1],"P12_early",m[2],m[3],"early_dir",path)
}))
print(head(variants[c("library","batch")]))

# 2. Batch, age and index distinguish libraries with repeated genotype suffixes.
gst <- do.call(rbind,lapply(files(sorted_bams,"2*_GST-MeCP2_*_aligned_reads.bam"),function(path) {
  m <- capture(path,"/([0-9]{6})_index_([0-9]+)_Bap1_Math1_(P90|adult|P13|P12)_(ctrl|mut)([0-9])_GST")
  stage <- if (m[3]=="P90") "adult" else m[3]
  record(paste0("GST_",m[1],"_i",m[2],"_",stage,"_",m[4],m[5]),"GST-MeCP2",stage,m[4],m[5],m[1],path)
}))
ring <- do.call(rbind,lapply(files(sorted_bams,"sorted_26*_RING1B_*_aligned_reads.bam"),function(path) {
  m <- capture(path,"sorted_([0-9]{6})_index_([0-9]+)_Bap1Math1_adult_(ctrl|mut)_RING1B")
  record(paste0("RING1B_",m[1],"_i",m[2],"_",m[3]),"RING1B","adult",m[3],m[2],m[1],path)
}))
p12 <- do.call(rbind,lapply(files(sorted_bams,"P12/*_aligned_reads.bam"),function(path) {
  if (grepl("_H2AK119ub",path)) {
    m <- capture(path,"index_([0-9]+)_early_(ctrl|mut)_([0-9])_H2AK119ub")
    id <- paste0("H2AK119ubEarly",if (m[2]=="ctrl") "Ctrl" else "Mut",m[3])
    record(id,"H2AK119ub","P12",m[2],m[3],"P12_ub",path)
  } else {
    m <- capture(path,"sorted_(H3K27ac|H3K27me3)Early(Ctrl|Mut)([0-9])_(SRR[0-9]+)")
    record(paste0(m[1],"Early",m[2],m[3]),m[1],"P12",tolower(m[2]),m[3],paste0("P12_",m[1]),path)
  }
}))
wild <- files(early_path,"H2AK119ub_dev/sorted_H2AK119ub_ctrl_*_aligned_reads.bam")
wild <- do.call(rbind,lapply(wild,function(path) {
  m <- capture(path,"ctrl_([0-9])_(early|late)")
  record(paste0("H2AK119ub_WTdev_",m[2],m[1]),"H2AK119ub_WTdev",m[2],"wt_dev",m[1],
         "Parmar_dev",path,role="reference_external")
}))
bams <- rbind(atac,variants,early,gst,ring,p12,wild)

# 3. Distinguish proxy-only tracks from paired sources used to calibrate
# them. Keep non-cohort tracks visible before applying the name screen.
track_files <- files(normalization,"sorted_*_aligned_reads.bam_norm.bw")
selected <- grepl("Bap1|BAP1|Math1|H2AZ",basename(track_files))
write_precise(data.frame(path=track_files[!selected],reason="Outside Bap1 or H2A.Z name screen"),
              file.path(out,"track_exclusions.tsv"))
keys <- sub("_aligned_reads[.]bam$","",gsub("sorted_","",basename(bams$path)))
named <- paste0("([0-9]{6})_index_([0-9]+)_Bap1_?Math1_(?:(adult|P90|P12|P13)_)?",
                "(?:pAG_(?:new|old)_)?(ctrl|mut)_?([0-9])?_(.+?)_S[0-9]+")
tracks <- do.call(rbind,lapply(track_files[selected],function(path) {
  file <- basename(path)
  key <- sub("_aligned_reads[.]bam_norm[.]bw$","",gsub("sorted_","",file))
  if (grepl(named,file,perl=TRUE)) {
    m <- capture(file,named)
    batch <- m[1]
    stage <- if (m[3] %in% c("","P90")) "adult" else m[3]
    mark <- m[6]
    label <- m[4]
    rep <- if (nzchar(m[5])) m[5] else m[2]
    id <- paste0(mark,"_",batch,"_i",m[2],"_",stage,"_",label,m[5])
  } else {
    m <- capture(file,"sorted_(H2AZ|H2AZac|H2AZub)_(ctrl|mut)_([0-9])_(early|late)")
    mark <- m[1]
    label <- m[2]
    rep <- m[3]
    stage <- if (m[4]=="early") "P12_early" else "adult"
    batch <- paste0("H2AZ_",m[4])
    id <- paste0(mark,"_",if (m[4]=="early") "early" else "adult","_",label,rep)
  }
  paired <- any(endsWith(key,keys) | endsWith(keys,key)) || startsWith(mark,"H2AZ") ||
            startsWith(mark,"GST") || (mark=="RING1B" && batch %in% c("260810","260430"))
  record(id,mark,stage,label,rep,batch,path,"bigwig",if (paired) "validation" else "primary")
}))

# 4. The 260812 reads were released during the original audit. If needed,
# restore read-one filenames from the preserved job manifest, then parse
# them afresh. The source filename spelling "Crtl" denotes a control.
reads <- files(fastq,"260812_index_*_R1_001.fastq.gz")
archived <- read.delim(old_jobs,header=FALSE,quote="",col.names=c("id","paths"))
expected <- unlist(strsplit(archived$paths,";",fixed=TRUE))
if (!all(expected %in% reads)) {
  cat(sum(!file.exists(expected)),"absent source lanes. Using recorded paths for library identity.\n")
  reads <- unique(c(reads,expected))
}
reads <- sort(reads,method="radix")
lanes <- do.call(rbind,lapply(reads,function(path) {
  m <- capture(path,"260812_index_([0-9]+)_(Bap1|PRC1)_(Crtl|mut)_(H2AK119ub|H3K27ac|H3K27me3)_S[0-9]+_(L00[0-9])_R1")
  gt <- if (m[3]=="Crtl") "ctrl" else "mut"
  record(paste0(m[4],"_260812_i",m[1],"_",m[2],"_",gt),m[4],"unknown",gt,m[1],
         paste0("260812_",m[2]),path,"fastq")
}))
jobs <- do.call(rbind,lapply(unique(lanes$library),function(id) {
  x <- lanes[lanes$library==id,]
  first <- x[1,]
  first$path <- paste(x$path,collapse=";")
  first
}))
libraries <- rbind(bams,tracks,jobs)
stopifnot(!anyDuplicated(libraries[c("library","source")]))
paths <- strsplit(libraries$path,";",fixed=TRUE)
availability <- data.frame(libraries[c("library","source","role")],files=lengths(paths),
                            present=vapply(paths,function(p) sum(file.exists(p)),integer(1)))
print(with(libraries,table(source,role)))
write_precise(libraries,file.path(out,"libraries.tsv"))
write_precise(availability,file.path(out,"availability.tsv"))
cat(nrow(libraries),"records written to",out,"\n")
