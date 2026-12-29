# 65_gst_runs/section_65ga01_libraries.R
# Which GST libraries could have contributed to the adult and young comparisons?
# Unit    One GST-MeCP2 CUT&RUN library and its BAM, fragments and merged-read tracks.
# Inputs  02b library identities, 66n1 BAM and fragment records, lab alignment headers.
# Outputs 65_gst_runs/tables/ libraries.tsv, normalization_files.tsv,
#         index_counts.tsv.gz, headers.tsv, read_pairs.tsv and inputs.tsv.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_runs/section_65ga01_libraries.R

suppressPackageStartupMessages(library(data.table))
source("65_gst_runs/input_tables.R")
source("66_noncg/GST_fragments.R")
dir.create(run_tables,recursive=TRUE,showWarnings=FALSE)
samtools <- Sys.getenv("SAMTOOLS",file.path(work,"environments/mariner_env/bin/samtools"))
libraries <- as.data.frame(gst_catalog())
bam <- basename(libraries$path)

# 1. Keep the age token P90 separate from the broader adult analysis
# group. The sequencing date and index provide a second library key.
parts <- regmatches(bam,regexec("^([0-9]+)_index_([0-9]+)_Bap1_Math1_(P12|P13|P90|adult)_(ctrl|mut)([0-9])_GST-MeCP2_S([0-9]+)_",bam))
if (any(lengths(parts)!=7)) stop("Unrecognized library ",bam[which(lengths(parts)!=7)[1]])
fields <- do.call(rbind,parts)
labels <- data.frame(track=libraries$track,stage=libraries$stage,genotype=libraries$condition,
   batch=libraries$batch,replicate=libraries$replicate,role=libraries$role,bam=libraries$path,
   h5=file.path(gst_fragment_dir,paste0(libraries$track,".h5")),index=as.integer(fields[,3]),
   age_token=fields[,4],sample_number=as.integer(fields[,7]))
labels$group <- ifelse(labels$stage=="adult",paste0("a",labels$batch),labels$stage)
labels$lib <- paste0(labels$group,"_",labels$genotype,labels$replicate)
labels$short <- paste(labels$batch,"index",labels$index,labels$age_token,
                      paste0(labels$genotype,labels$replicate),sep="_")
stopifnot(all(labels$batch==fields[,2]),all(labels$genotype==fields[,5]),
   all(labels$replicate==as.integer(fields[,6])),!anyDuplicated(labels$lib),
   all(labels$stage==ifelse(fields[,4]=="P90","adult",fields[,4])))
labels$norm_bw <- file.path(bw_dir,sub("_rnorm.bw$",".bw",basename(libraries$relative)))
labels$rnorm_bw <- file.path(bw_dir,basename(libraries$relative))
for (field in c("bam","h5","norm_bw","rnorm_bw")) {
  missing <- !file.exists(labels[[field]])
  if (any(missing)) stop("Missing ",labels[[field]][which(missing)[1]])
}
print(with(labels,table(stage,batch,genotype)))
print(subset(labels,sample_number==48))

# 2. The lab RPKM track and the percentile-scaled track refer to the
# same alignment. Preserve the pooled files as separate measurements.
tracks <- data.frame(name=as.vector(rbind(paste0(labels$track,"__rnorm"),paste0(labels$track,"__norm"))),
       path=as.vector(rbind(labels$rnorm_bw,labels$norm_bw)))
tracks <- rbind(tracks,data.frame(name=c("pooled_MeCP2Ctrl","pooled_MeCP2Mut"),
       path=file.path(bw_dir,c("MeCP2Ctrl.bw","MeCP2Mut.bw"))))
tracks$worker <- (seq_len(nrow(tracks))-1L)%%4L
tracks$bytes <- file.size(tracks$path)
stopifnot(!anyNA(tracks$bytes),!anyDuplicated(tracks$path))
write_precise(tracks,file.path(run_tables,"normalization_files.tsv"))

# 3. A proper-pair filter is recorded in most alignment headers.
# Check the actual header, not just the shared filename suffix.
read_header <- function(path) {
  lines <- system2(samtools,c("view","-H","--no-PG",shQuote(path)),stdout=TRUE)
  stopifnot(any(startsWith(lines,"@HD")),any(grepl("SO:coordinate",lines)))
  steps <- lines[startsWith(lines,"@PG")]
  data.frame(bam=basename(path),bytes=file.size(path),
    proper_pair_filter=sum(grepl("view -bh -f 3 -F 4 -F 8",steps,fixed=TRUE)),
    steps=length(steps),primary_filter=paste(grep("samtools view",steps,value=TRUE),collapse=" / "))
}
headers <- do.call(rbind,lapply(labels$bam,read_header))
print(headers[headers$proper_pair_filter==0,c("bam","bytes","steps")])
write_precise(headers,file.path(run_tables,"headers.tsv"))

# 4. Index totals include any mapped end, even if its mate is absent.
# Compare the total with numbers of proper, positive-span templates
# in the independently reconstructed fragment indices.
read_index <- function(path) {
  stats <- system2(samtools,c("idxstats",shQuote(path)),stdout=TRUE)
  x <- read.delim(text=stats,header=FALSE,col.names=c("chrom","length","mapped","unmapped"))
  x$bam <- basename(path)
  x
}
index <- do.call(rbind,lapply(labels$bam,read_index))
pairs <- do.call(rbind,lapply(labels$track,function(id) {
  record <- readRDS(file.path(gst_fragment_dir,paste0(id,".rds")))$report
  as.data.frame(record)[c("track","all","proper_autosomal","positive_tlen","negative_tlen",
                          "zero_tlen","secondary_supp","n1","n2","unique_fragments")]
}))
for (field in c("mapped","unmapped","chrM","chrX","aut")) {
  labels[[paste0("bam_",field)]] <- vapply(bam,function(name) {
    d <- index[index$bam==name,]
    if (field=="mapped" || field=="unmapped") return(sum(d[[field]]))
    use <- if (field=="aut") d$chrom %in% autosomes else d$chrom==field
    sum(d$mapped[use])
  },0)
}
stopifnot(identical(pairs$track,labels$track),all(pairs$all==labels$bam_mapped+labels$bam_unmapped))
write_precise(index,file.path(run_tables,"index_counts.tsv.gz"))
write_precise(pairs,file.path(run_tables,"read_pairs.tsv"))
write_precise(labels,file.path(run_tables,"libraries.tsv"))

# 5. Record the two adult, two age and two young comparisons. Input
# and output order of the normalized count matrices need not coincide.
sources <- c(vapply(c("feb",names(releases)),table_file,""),
             vapply(c("aug","agectrl","agemut"),table_file,"",counts=TRUE))
receipt <- data.frame(path=sources,bytes=file.size(sources),
   sha256=vapply(sources,function(path) digest::digest(file=path,algo="sha256"),""))
print(receipt[c("path","bytes")])
write_precise(receipt,file.path(run_tables,"inputs.tsv"))
cat("Saved",nrow(labels),"libraries and",nrow(tracks),"signal paths in",run_tables,"\n")
