# 69_granule_dna/section_69gd13_control_reads.R
# Which candidate pairs support the reported lambda spike-in?
# Unit    A control fragment within the first two million pairs of one lane.
# Inputs  69gd01 lane identities, retained control FASTQs and genomic probes,
#         phage and plasmid reference, optional local normalized SRA archives.
# Outputs 69_granule_dna/controls/*.rds and tables/control_{ranges,hits,probes}.tsv.
# From research/R in mariner_env run   Rscript 69_granule_dna/section_69gd13_control_reads.R

source("69_granule_dna/lambda_pairs.R")
source("shared/precision.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
saved <- file.path(work,"retained/granule_dna")
archives <- Sys.getenv("BAP1_GRANULE_ARCHIVES",file.path(work,"downloads/granule_dna"))
fasta <- file.path(repos,"mariner_hi-c/biomodal/emseq/EM-seq/assets/methylation_controls.fa")
out <- "69_granule_dna/tables"
controls <- "69_granule_dna/controls"
dir.create(controls,showWarnings=FALSE)
lanes <- read.delim(file.path(out,"runs.tsv"))
stopifnot(all(lanes$cycles==151L & lanes$spots>2000000L))

# 1. The control mapper uses three candidate 29-mers per mate and a
# 90–950 bp fragment. Only the plasmid can wrap around the origin.
# A lone plasmid hit is not evidence of a documented plasmid spike-in.
ref <- control_reference(fasta)
seeds <- control_index(ref)
print(data.frame(ref[c("name","reverse","circular","n")],unique_seeds=tabulate(seeds$strand,4L)))
sources <- c(program=file.path(work,"retained/sequence/gu/stream_controls"),
             reference=fasta,source="../investigations/sequence/stream.py")
identities <- vapply(sources,block_digest,"")
trial <- read_lambda_pairs(file.path(saved,"controls",paste0(lanes$run[1],"_prefix")),lanes$run[1])
print(head(match_controls(trial,ref,seeds)))

# 2. Confirm that two separate control and genomic extractions start
# with identical first 1,024 pairs. Retest control selection for the
# 16,384 surviving unselected pairs and any full local archive present.
origins <- support <- checks <- list()
for (i in seq_len(nrow(lanes))) {
  lane <- lanes[i,]
  run <- lane$run
  folder <- file.path(saved,"controls",paste0(run,"_prefix"))
  origins[[run]] <- lambda_receipt(folder,lane,identities)
  prefix <- readLines(file.path(saved,"blocks",run,"1/probe.tab"))
  stopifnot(identical(readLines(file.path(folder,"raw.probe")),prefix[1:1024]))
  probe <- decode_spots(prefix,151L,1L)
  found <- select_control_candidates(probe,ref,seeds)
  reads <- read_lambda_pairs(folder,run)
  opening <- reads[reads$spot<=nrow(probe),]
  stopifnot(nrow(probe)==16384L,nrow(opening)==nrow(found),all(opening==found))
  archive <- file.path(archives,paste0(run,".sra"))
  if (file.exists(archive)) {
    stopifnot(file.size(archive)==lane$archive_bytes,tools::md5sum(archive)==lane$md5)
    recovered <- scan_lambda_prefix(archive,run,ref,seeds)
    stopifnot(nrow(recovered)==nrow(reads),all(recovered==reads))
    reads <- recovered
  }

  # 3. Assign both mates, discard incompatible placements and allow up
  # to four incompatible interior bases. Keep all accepted cytosines,
  # including overlaps and low-quality cycles for the next section.
  placements <- match_controls(reads,ref,seeds)
  stopifnot(all(!is.na(placements$first) | !is.na(placements$second)))
  mapped <- call_control_bases(reads,placements,ref)
  hits <- mapped$fragments
  calls <- mapped$calls
  stopifnot(identical(unique(calls$spot),hits$spot[hits$accepted]),
            all(calls$errors<=4L),!anyDuplicated(calls[c("spot","mate","cycle")]),
            all(calls$cycle==ifelse(calls$mate==1L,calls$offset,calls$length-1L-calls$offset)))
  support[[run]] <- data.frame(run,pairs=2000000L,name=ref$name,reverse=ref$reverse,
    hit1=tabulate(hits$first,nbins=4L),hit2=tabulate(hits$second,nbins=4L),
    paired=tabulate(hits$first[hits$accepted],nbins=4L))
  checks[[run]] <- data.frame(run,unselected=nrow(probe),matched=nrow(found),candidates=nrow(reads),
    compatible=sum(hits$compatible),accepted=sum(hits$accepted),calls=nrow(calls),
    complete_prefix=file.exists(archive))
  saveRDS(mapped,file.path(controls,paste0(run,".rds")))
}
diagnostics <- do.call(rbind,support)
probes <- do.call(rbind,checks)
print(probes)
print(aggregate(cbind(hit1,hit2,paired)~name,diagnostics,sum))
write_precise(do.call(rbind,origins),file.path(out,"control_ranges.tsv"))
write_precise(diagnostics,file.path(out,"control_hits.tsv"))
write_precise(probes,file.path(out,"control_probes.tsv"))
cat("Saved all control candidate assignments and",sum(probes$calls),"observations under",controls,"\n")
