# 29_shipman/section_29sh08_mapping_evidence.R
# How many of the same sampled mouse templates map to each reference?
# Unit    one submitted draw, source interval, alignment block and proper autosomal pair
# Inputs  29sh06–07 runs and draws, retained binary products, range JSON receipts and mm10 lengths
# Outputs all retained endpoint fields and verified sample, source and alignment boundaries
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh08_mapping_evidence.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_reference/chip_sources.R")
archive <- file.path(study,"assay_controls")
library(jsonlite)
manifest <- fread(file.path(out,"read_sources.tsv"),integer64="double")
target <- 1500000L
source("29_shipman/packed_fragments.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
records <- file.path(work,"scratch/polycomb/depletion")
packed_reader <- file.path(work,"retained/fragments/pairs")
indices <- c(hard="/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10",
             full=file.path(work,"reference_data/mm10_full/mm10"))
draws <- fread(file.path(out,"spot_draws.tsv"))
ranges <- fread(file.path(out,"source_ranges.tsv"))
metrics <- c("all_pairs","proper","autosomes","mapq30","sex_x","sex_y","disagree_tlen")
folder <- file.path(out,"fragments")
dir.create(folder,showWarnings=FALSE)

# 29sh08.1  Reopen the first untrimmed, paired, mouse-only alignment ----
# MAPQ is the lesser of two mate scores. Bowtie2 was run with --dovetail,
# --phred33 and --seed 1. All properly paired autosomal hits were kept
# here, before the optional read-quality and duplicate filters.
example <- file.path(archive,paste0(draws$accession[1L],"_pairs.bin"))
print(decode_templates(readBin(example,"raw",n=12L*6L)))
available <- CJ(accession=draws$accession,reference=names(indices))
available[,location:=ifelse(reference=="hard",archive,file.path(archive,"full"))]
available[,binary:=file.path(location,paste0(accession,"_pairs.bin"))]
available[,record:=file.path(location,paste0(accession,"_pairs.json"))]
available[,supplied:=file.exists(binary) & file.exists(record)]
available[,id:=paste(reference,accession,sep="_")]
print(available[,.(accession,reference,supplied)])
write_precise(available,file.path(out,"alignment_inputs.tsv"))

# 29sh08.2  Decode and check the complete surviving products ----
# The lab index contains many additional Ns. The other index restores
# those bases. Keep the two references separate and keep 1.5 million
# selected spots as the denominator even for libraries with few hits.
mapped <- list()
for (i in which(available$supplied)) {
  entry <- available[i]
  meta <- manifest[accession==entry$accession]
  note <- fromJSON(entry$record)
  stopifnot(meta$accession==note$accession,meta$mark==note$mark,
      meta$rep==note$rep,meta$gsm==note$gsm,note$all_pairs==target)
  bytes <- readBin(entry$binary,"raw",n=file.size(entry$binary))
  observed_sha <- digest::digest(bytes,algo="sha256",serialize=FALSE)
  d <- decode_templates(bytes)
  valid <- d$ch %in% 1:19 & d$left>=0L & d$span>0 & d$left+d$span<=bp[autos[d$ch]]
  if (any(!valid)) {
    print(d[which(!valid)[1L]])
    stop("Invalid autosomal coordinate in ",entry$id)
  }
  stopifnot(all(d$fwd_r1 %in% 0:1),note$sha==observed_sha,nrow(d)==note$autosomes,
        sum(d$mapq>=30L)==note$mapq30,identical(encode_templates(d),bytes))
  saveRDS(d,file.path(folder,paste0(entry$id,".rds")))
  mapped[[entry$id]] <- cbind(meta[,.(accession,gsm,mark,rep)],reference=entry$reference,
          sha=observed_sha,as.data.table(note[metrics]))
}
mappings <- rbindlist(mapped)
print(mappings[,.(reference,mark,rep,proper,autosomes,mapq30,map_rate=proper/all_pairs)])
write_precise(mappings,file.path(out,"mappings.tsv"))

# 29sh08.3  Reconcile every completed extraction and alignment range ----
# Original paired FASTQs were removed. The retained range receipts
# identify the source boundaries and mate digests. Alignment pieces
# can be checked against the actual concatenated binary, byte by byte.
full <- mappings[reference=="full"]
stopifnot(setequal(full$accession,draws[full_received==TRUE,accession]))
source_parts <- alignment_parts <- proof <- list()
for (id in full$accession) {
  meta <- manifest[accession==id]
  draw <- draws[accession==id]
  registered <- full[accession==id]
  root <- file.path(records,id)
  original <- fromJSON(file.path(root,"source.json"))
  stopifnot(original$bytes==meta$nbytes,original$uri==meta$source,original$md5==meta$md5)
  requested <- ranges[accession==id]
  source_parts[[id]] <- rbindlist(lapply(seq_len(nrow(requested)),function(j) {
    r <- requested[j]
    path <- file.path(root,paste0("part_",r$first-1L,".json"))
    block <- fromJSON(path)
    stopifnot(block$first==r$first,block$last==r$last,block$pairs==r$selected)
    data.table(accession=id,first=r$first,last=r$last,bases=block$total,selected=r$selected,
               sha_mate1=block$sha[1L],sha_mate2=block$sha[2L],metadata_sha=fingerprint(path))
  }))
  stopifnot(sum(source_parts[[id]]$bases)==meta$bases,sum(source_parts[[id]]$selected)==target)
  records_here <- list.files(root,pattern="^[0-9]+[.]json$")
  offsets <- as.integer(sub("[.]json$","",records_here))
  path <- file.path(archive,"full",paste0(id,"_pairs.bin"))
  bytes <- readBin(path,"raw",n=file.size(path))
  cursor <- count <- 0L
  parts <- list()
  for (k in order(offsets)) {
    path <- file.path(root,records_here[k])
    check <- fromJSON(path)
    stopifnot(check$offset==offsets[k],check$offset==count,check$all_pairs %in% c(125000L,375000L),
        check$reference==indices[["full"]],check$reader==fingerprint(packed_reader))
    length_bytes <- check$autosomes*12L
    block <- bytes[cursor+seq_len(length_bytes)]
    stopifnot(digest::digest(block,algo="sha256",serialize=FALSE)==check$sha,
              sum(decode_templates(block)$mapq>=30L)==check$mapq30)
    parts[[length(parts)+1L]] <- cbind(accession=id,metadata_sha=fingerprint(path),as.data.table(check))
    count <- count+check$all_pairs
    cursor <- cursor+length_bytes
  }
  sections <- rbindlist(parts)
  stopifnot(count==target,cursor==length(bytes),
           all(colSums(sections[,..metrics])==as.numeric(registered[,..metrics])))
  alignment_parts[[id]] <- sections
  proof[[id]] <- cbind(meta[,.(accession,gsm,source,nbytes,md5,selected=target,sra_spots=reads)],
           draw[,.(sha_mate1,sha_mate2,original_mask_sha)],final_sha=registered$sha,segments=nrow(sections),
           registered[,..metrics])
}
print(rbindlist(alignment_parts)[,.N,by=.(accession,all_pairs)])
write_precise(rbindlist(proof),file.path(out,"depletion_subset_full_verification.tsv"))
write_precise(rbindlist(source_parts),file.path(out,"depletion_subset_original_ranges.tsv"))
write_precise(rbindlist(alignment_parts),file.path(out,"depletion_subset_alignment_checks.tsv"))
cat("Saved",nrow(mappings),"available mappings and the decoded proper pairs in",out,"\n")
