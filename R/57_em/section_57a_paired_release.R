# 57_em/section_57a_paired_release.R
# Do eight adult EM-seq pools provide both strand measurements at a requested CpG?
# Unit: a selected mm10 plus-strand C, a pool and a strand.
# Inputs: 56a target order, delivered compressed export, 01a pool map, 66a1 sample names,
# 50d control calls, 53e nucleotide codes and the mm10 reference.
# Outputs: 57_em/tables/{paired.rds,export.tsv,export_manifest.json,R_depth.tsv,contexts.tsv}
# Working directory: research/R
# Rscript 57_em/section_57a_paired_release.R

source("56_direction/methylkit_slots.R")
source("53_sequence/word_grid.R")
tables <- "57_em/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
archive <- Sys.getenv("BAP1_EM_ARCHIVE","../investigations/em_strands/input/cg_strands.zip")
request <- "56_direction/tables"
panel <- readRDS(file.path(request,"em_panel.rds"))
spec <- jsonlite::read_json(file.path(request,"panel.json"),simplifyVector=TRUE)
cross <- read.delim("01_measurements/tables/deep_EM_evoC.tsv")
laboratory <- read.delim("66_noncg/tables/deep_meta.tsv")
controls <- data.table::fread("50_assay_controls/connected/tables/em_control_calls.tsv.gz",data.table=FALSE,nThread=1L)
samples <- spec$libraries$sample
sides <- c("plus","minus")
cutoffs <- c(1,3,5,10)
words <- read_preferences()$words
stopifnot(!anyDuplicated(cross$tag),nrow(cross)==24L,!anyDuplicated(laboratory$sample_id))
hash <- function(bytes) digest::digest(bytes,algo="sha256",serialize=FALSE)

# 1. The binary slots have no coordinate field. The request digest and
# the order of the sampled rows therefore determine the interpretation
# of every number. An undetected one-row displacement changes the study.
files <- unzip(archive,list=TRUE)
stopifnot(setequal(files$Name,c("manifest.json",paste0(samples,".bin"))),nrow(files)==9L)
read_entry <- function(file) {
  con <- unz(archive,file,open="rb")
  on.exit(close(con))
  size <- files$Length[match(file,files$Name)]
  bytes <- readBin(con,"raw",n=size+1L)
  if (length(bytes)!=size) stop("Incorrect length for ",file)
  bytes
}
json <- read_entry("manifest.json")
manifest <- jsonlite::fromJSON(rawToChar(json),bigint_as_char=TRUE)
records <- manifest$libraries
request_hash <- digest::digest(file=file.path(request,"sites.tsv.gz"),algo="sha256")
target <- read.delim(file.path(request,"sites.tsv.gz"))
keys <- match(panel$chrom,paste0("chr",1:19))*1e9+panel$pos0
stopifnot(spec$assembly=="mm10",spec$sites==nrow(panel),manifest$targets==nrow(panel),
          spec$sha256==request_hash,manifest$panel_sha256==request_hash,
          manifest$format=="mm10_forward_C_1based_F_then_R_uint32_n_uint16_freqC_x100_le",
          identical(samples,records$sample),all(target$chrom==panel$chrom),
          all(target$base==panel$pos0+1L),all(diff(keys)>=2),all(panel$tail | panel$background),
          all(panel$start==panel$pos0%/%500L*500L),all(panel$code %in% 0:4095))
print(table(panel$tail,panel$background))
writeBin(json,file.path(tables,"export_manifest.json"))

# 2. Verify identity using animal tags and pUC19 measurements independently
# of genomic coverage. A pair has three contributing animals. The pilot
# comparison uses one of the male tags and is a separate assay.
shape <- c(nrow(panel),length(samples),2L)
depth <- reported <- array(0,shape,dimnames=list(NULL,samples,sides))
received <- list()
for (j in seq_along(samples)) {
  sample <- samples[j]
  label <- spec$libraries[j, ]
  record <- records[j, ]
  donors <- cross[cross$em_sample==sample, ]
  tags <- strsplit(sample,"_",fixed=TRUE)[[1]]
  sex <- substr(tags[2],1,1)
  batch <- as.integer(substr(tags[2],2,2))
  genotype <- tags[1]
  plasmid <- controls[controls$sample==sample, ]
  stopifnot(record$file==paste0(label$prefix,"_CpG.methylKit.gz"),
     laboratory$library[match(sample,laboratory$sample_id)]==label$prefix,
     nrow(donors)==3L,all(donors$library==label$prefix),length(unique(donors$sample))==1L,
     all(donors$condition==genotype),all(donors$sex==sex),all(donors$batch==batch),
     sum(!is.na(donors$pilot))==as.integer(sex=="M"),record$control_matches,
     record$control_rows==nrow(plasmid),nrow(plasmid)==346L,record$control_hash==label$plasmid,
     control_fingerprint(plasmid)==label$plasmid)

  # 3. Slot k contains a four-byte depth followed by a two-byte C
  # percentage in hundredths. At depth below 10,000 two integer counts
  # cannot both round to this percentage. Preserve the percentage if
  # the depth is higher and mark a zero-depth observation missing.
  bytes <- read_entry(paste0(sample,".bin"))
  stopifnot(hash(bytes)==record$records_sha256,length(bytes)==nrow(panel)*12)
  slots <- unpack_slots(bytes)
  n <- slots$n
  p <- slots$hundredths
  present <- n>0
  stopifnot(all(colSums(present)==c(record$panel_forward,record$panel_reverse)),
            sum(rowSums(present)==2)==record$panel_paired,
            identical(bytes,slot_bytes(as.vector(t(n)),as.vector(t(p)))))
  count <- round(n*p/10000)
  error <- abs(10000*count-n*p)
  if (any(2*error>n)) {
    at <- which(2*error>n,arr.ind=TRUE)[1, ]
    print(panel[at[1],1:7])
    stop(sample," incompatible integer count on strand ",sides[at[2]])
  }
  depth[,j, ] <- n
  reported[,j, ] <- p
  for (k in 1:2) {
    d <- n[,k]
    called <- d>0
    received[[paste(sample,k)]] <- data.frame(record,sex,batch,genotype,evoC=unique(donors$sample),
       source_tag_ids=paste(donors$tag,collapse=","),strand=sides[k],observed=sum(called),
       depth_mean=mean(d[called]),depth_median=median(d[called]),depth_max=max(d),
       ambiguous=sum(d>=10000),panel_depth3=sum(rowSums(n>=3)==2),
       total_calls=sum(d),unique_c_calls=sum(count[d<10000,k]),
       maximum_error_percent=max(error[called,k]/d[called])/100)
  }
  cat(sample,sum(rowSums(n>=3)==2),"pairs at depth three or more\n")
}
stopifnot(!anyDuplicated(records$control_hash))
methylated <- round(depth*reported/10000)
value <- 100*methylated/depth
value[depth==0] <- NA_real_
value[depth>=10000] <- reported[depth>=10000]/100
methylated[depth>=10000] <- NA_real_
stopifnot(all(is.finite(value)==(depth>0)))
export <- dplyr::bind_rows(received)
write_precise(export,file.path(tables,"export.tsv"))
print(export[c("sample","strand","observed","depth_max","ambiguous","maximum_error_percent")])

# 4. Count paired sites at four depths, including every one-pool
# omission. Sample order is that of the EM manifest, distinct from evoC.
minimum <- pmin(depth[, ,1],depth[, ,2])
summaries <- lapply(cutoffs,function(cut) {
  available <- minimum>=cut
  others <- vapply(seq_along(samples),function(j) sum(rowSums(available[,-j])==7L),0)
  data.frame(minimum=cut,sample=c(paste0(samples,".bin"),"all"),
             paired=c(colSums(available),sum(rowSums(available)==8L)),all_others=c(others,NA))
})
coverage <- dplyr::bind_rows(summaries)
print(subset(coverage,sample=="all"))
write_precise(coverage,file.path(tables,"R_depth.tsv"))

# 5. Recheck each actual and displaced word from the reference genome.
# A shifted control uses a virtual CpG with the two flanks 21 bp away.
context <- lapply(unique(panel$chrom),function(chr) {
  z <- panel[panel$chrom==chr, ]
  bases <- BSgenome.Mmusculus.UCSC.mm10::Mmusculus[[chr]]
  literal <- function(start,width) as.character(Biostrings::Views(bases,start=start+1L,width=width))
  measured <- literal(z$pos0-3L,8L)
  control <- paste0(literal(z$pos0+18L,3L),"CG",literal(z$pos0+23L,3L))
  ok <- measured==words[z$code+1L] & control==words[z$shift+1L]
  if (!all(ok)) {print(z[which(!ok)[1],1:7]); stop("Check context on ",chr)}
  data.frame(chrom=chr,checked=sum(ok))
})
write_precise(dplyr::bind_rows(context),file.path(tables,"contexts.tsv"))
saveRDS(list(panel=panel,samples=samples,depth=depth,hundredths=reported,methylated=methylated,
             percent=value,min_depth=Reduce(pmin,as.data.frame(minimum))),file.path(tables,"paired.rds"))
cat("Saved",nrow(panel),"paired positions for",length(samples),"pools in",tables,"\n")
