# 29_visibility/section_29v02_reference_comparison.R
# What sequence differed between the two mouse indexes used for the paired reads?
# Unit    one contig, and one installed Bowtie2 index component
# Inputs  04a–b sequence and file checks, 27b index records and the core FASTA index
# Outputs 29_visibility/tables/ reference_mask_by_chrom, reference_mask_inputs and mask_h3k27_indices
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v02_reference_comparison.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_visibility/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
summary_path <- "04_reference/tables"
assembly <- "27_esc/tables/sources"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
core <- file.path(work,"reference_data/mm10.fa")

# 29v02.1  Compare the actual indexed sequences with an independent export ----
# 04a compares laboratory nucleotides against UCSC and 04b decodes
# both indexes. Here the historical core export contains 22 contigs.
# Exclude the remaining contigs from the additional N denominator.
decoded <- fread(file.path(summary_path,"index_sequences.tsv"))
seqs <- fread(file.path(summary_path,"sequence.tsv"))
main <- fread(paste0(core,".fai"),header=FALSE)
lab <- decoded[index=="lab"]
other <- decoded[index=="full"][match(lab$chrom,chrom)]
seqs <- seqs[match(lab$chrom,chrom)]
stopifnot(nrow(lab)==66L,all(lab$match),all(other$match),all(lab$length==other$length),
       all(lab$sha_index==seqs$sha_masked),all(other$sha_index==seqs$sha_full),
       all(lab$Ns==seqs$N_historical),all(main$V2==lab$length[match(main$V1,lab$chrom)]))
classes <- lab[,.(chrom,autosome=chrom %in% paste0("chr",1:19),core=chrom %in% main$V1,bp=length,
    inspect_N=Ns,lab_N=seqs$N_historical,inspect_sha=sha_index,lab_sha=expected,index_matches_lab=match,
    core_sha=seqs$sha_full,core_N=seqs$N_full,new_hard_mask=seqs$additional_N,mismatch_not_N=seqs$other_mismatch)]
classes[core==FALSE, c("core_sha","core_N","new_hard_mask","mismatch_not_N"):=list(NA_character_,NA_integer_,NA_integer_,NA_integer_)]
classes[,new_hard_prop:=new_hard_mask/bp]
stopifnot(!anyDuplicated(classes$chrom),all(classes[autosome==TRUE,core & mismatch_not_N==0L]))
print(classes[autosome==TRUE,.(bp=sum(bp),obscured=sum(inspect_N),extra=sum(new_hard_mask),
                  fraction=sum(new_hard_mask)/sum(bp))])
write_precise(classes,file.path(out,"reference_mask_by_chrom.tsv"))
sets <- list(autosomes=classes$autosome,shared=classes$core,all=rep(TRUE,nrow(classes)))
totals <- rbindlist(lapply(sets,function(keep) {
  x <- classes[which(keep)]
  data.table(bp=sum(as.numeric(x$bp)),inspect_N=sum(x$inspect_N),lab_N=sum(x$lab_N),
           core_N=sum(x$core_N,na.rm=TRUE),new_hard_mask=sum(x$new_hard_mask,na.rm=TRUE),
           mismatch_not_N=sum(x$mismatch_not_N,na.rm=TRUE))
}),idcol="group")
totals[,masked:=inspect_N/bp]
totals[,available:=1-masked]
print(totals)
write_precise(totals,file.path(out,"reference_mask_totals.tsv"))

# 29v02.2  Check the six components shared with 27b on each reference ----
# Nanosecond modification times in the alignment receipt guard against
# accidental replacement of an index during a split mapping job.
sources <- fread(file.path(summary_path,"source_files.tsv"))
inputs <- sources[!grepl("/mm10_full/",path),.(path,sha256,bytes)]
write_precise(inputs,file.path(out,"reference_mask_inputs.tsv"))
hard <- fread(file.path(assembly,"conway_reference.tsv"))[organism=="mouse"]
full <- fread(file.path(assembly,"conway_full_reference.tsv"))[organism=="mouse"]
parts <- fread(file.path(summary_path,"index_files.tsv"))
stopifnot(nrow(hard)==6L,nrow(full)==6L,all(hard$sha256==inputs$sha256[match(hard$path,inputs$path)]),
    all(full$sha256==parts$sha256[match(basename(full$path),parts$name)]),all(hard$sha256!=full$sha256))
# Keep the significant digits as text to avoid a double conversion.
modified_ns <- function(file) {
  fields <- system2("stat",c("-c",shQuote("%Y %y"),shQuote(file)),stdout=TRUE)
  paste0(sub(" .*","",fields),sub(".*[.]([0-9]+) .*","\\1",fields))
}
files <- rbind(hard,full)
prefix <- sub("[.](rev[.])?[1-4][.]bt2$","",files$path)
indices <- files[,.(reference=rep(c("hard","full"),each=6L),index_path=prefix,
     extension=sub("[.]bt2$","",substring(path,nchar(prefix)+2L)),path,bytes,
     mtime=vapply(path,modified_ns,""),sha256)]
stopifnot(all(file.size(indices$path)==indices$bytes),all(nchar(indices$mtime)==19L),
     uniqueN(indices$index_path)==2L)
print(indices[,.(components=.N,bytes=sum(as.numeric(bytes))),by=reference])
fwrite(indices,file.path(out,"mask_h3k27_indices.tsv"),sep="\t",quote=FALSE)
cat("Saved sequence agreement and both alignment index identities in",out,"\n")
