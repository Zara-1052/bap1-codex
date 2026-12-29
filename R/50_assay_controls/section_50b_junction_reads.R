# 50_assay_controls/section_50b_junction_reads.R
# Are apparent pUC19 modifications concentrated on reads that share
# alignment endpoints and the same adjacent sequence?
# Unit: a pUC19 alignment in one library, then one strand-site count.
# Inputs: 50a library key, pUC19 counts and the original control BAMs.
# Outputs: 50_assay_controls/tables/{puc19_reads,recounted_cg}.tsv.gz,
# junction_reads.tsv and clip_hashes.tsv. Working directory: research/R
# Rscript 50_assay_controls/section_50b_junction_reads.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("50_assay_controls/read_calls.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
tables <- "50_assay_controls/tables"
left_boundary <- 237L
right_boundary <- 309L
minimum_clip <- 10L
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
key <- readRDS(file.path(tables,"library_key.rds"))
samples <- key$samples
reported <- data.table::fread(file.path(tables,"puc19_cg.tsv.gz"),data.table=FALSE)
data.table::setDTthreads(1L)

# 1. Follow one aligned read. MM separates typed 5mC, typed 5hmC and
# a third unresolved class. Check the skipped-cytosine indices on the
# original molecular strand before assigning reference positions.
example <- read_control_alignments(file.path(repos,samples$file[1]),key$bases)
i <- which(grepl(",",example$tag,fixed=TRUE))[1]
print(example[i,c("start","cigar","reverse","width","tag")])
one <- aligned_calls(example[i,],GenomicAlignments::explodeCigarOps(example$cigar[i])[[1]],
                     GenomicAlignments::explodeCigarOpLengths(example$cigar[i])[[1]],key$plus)
print(data.frame(pos=one$pos,state=c("unmodified","mc","hmc","uncertain")[one$state+1]))

# 2. Recount each reported strand position independently of the vendor
# counts. A mismatch at either the reference CpG or the query C/G
# makes that base ineligible. Keep empty reads for the sample denominator.
recount <- function(meta) {
  bam <- read_control_alignments(file.path(repos,meta$file),key$bases)
  ops <- GenomicAlignments::explodeCigarOps(bam$cigar)
  widths <- GenomicAlignments::explodeCigarOpLengths(bam$cigar)
  calls <- lapply(seq_len(nrow(bam)),function(i) aligned_calls(bam[i,],ops[[i]],widths[[i]],key$plus))
  per_read <- t(vapply(calls,function(x) tabulate(x$state+1L,4L),integer(4)))
  left <- vapply(calls,"[[",0,"left")
  right <- vapply(calls,"[[",0,"right")
  end <- vapply(calls,"[[",0,"end")
  at_left <- bam$start==left_boundary & left>=minimum_clip
  at_right <- end==right_boundary & right>=minimum_clip
  reads <- data.frame(sample_id=meta$sample_id,start=bam$start,end,cigar=bam$cigar,
            strand=ifelse(bam$reverse,"-","+"),left_clip=left,right_clip=right,
            junction=at_left | at_right,denominator=rowSums(per_read),mc=per_read[,2],
            hmc=per_read[,3],uncertain=per_read[,4],modc=rowSums(per_read[,2:4]),
            condition=meta$condition,release=meta$release)
  position <- unlist(lapply(calls,"[[","pos"),use.names=FALSE)
  state <- unlist(lapply(calls,"[[","state"),use.names=FALSE)
  strand <- match(position,key$positions)
  stopifnot(!anyNA(strand))
  n <- length(key$positions)
  direct <- data.frame(puc19_pos0=key$positions,denominator=tabulate(strand,n),
              mc=tabulate(strand[state==1],n),hmc=tabulate(strand[state==2],n),
              modc=tabulate(strand[state>0],n),uncertain=tabulate(strand[state==3],n),
              sample_id=meta$sample_id,condition=meta$condition,release=meta$release)
  sites <- reported[reported$release==meta$release & reported$sample_id==meta$sample_id,]
  j <- match(direct$puc19_pos0,sites$puc19_pos0)
  for (name in c("denominator","mc","hmc","modc","uncertain")) {
    wrong <- which(is.na(j) | direct[[name]]!=sites[[name]][j])
    if (length(wrong)) {
      print(direct[wrong[1],])
      stop(name," disagrees at ",meta$sample_id," ",meta$release)
    }
  }

  # 3. A read crossing both endpoints contributes once to the read
  # count, twice to the side-specific evidence. Save only digests.
  index <- c(which(at_left),which(at_right))
  side <- c(rep("left",sum(at_left)),rep("right",sum(at_right)))
  size <- c(left[at_left],right[at_right])
  clips <- data.frame(index,side,length=size)
  clips <- arrange(clips,index)
  clips$sample_id <- rep(meta$sample_id,nrow(clips))
  clips$release <- rep(meta$release,nrow(clips))
  for (k in seq(10,40,5)) {
    digests <- rep(NA_character_,nrow(clips))
    for (direction in c("left","right")) {
      ok <- which(clips$side==direction & clips$length>=k)
      if (!length(ok)) next
      row <- clips$index[ok]
      outside <- if (direction=="left") substr(bam$seq[row],1,left[row]) else
        substring(bam$seq[row],bam$width[row]-right[row]+1L)
      digests[ok] <- clip_support(outside,direction,k)
    }
    clips[[paste0("k",k)]] <- digests
  }
  cat(meta$release,meta$sample_id,nrow(reads),"reads,",sum(reads$junction),"junctions and",
      length(j),"strand positions checked\n")
  list(reads=reads,sites=direct,clips=clips)
}
results <- parallel::mclapply(seq_len(nrow(samples)),function(i) recount(samples[i,]),
                             mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(samples$sample_id[bad[1]]," ",results[[bad[1]]])
reads <- bind_rows(lapply(results,"[[","reads"))
strand_sites <- bind_rows(lapply(results,"[[","sites"))
clips <- bind_rows(lapply(results,"[[","clips"))
junctions <- transmute(clips,release,sample_id,side,length,flank10_sha256=k10)
print(reads %>% filter(release=="current") %>% group_by(condition,junction) %>%
   summarise(n=n(),across(c(denominator,mc,hmc,modc),sum),.groups="drop"))

# 4. Ask whether a single adjacent sequence recurs across libraries.
# Filter on the available length before finding the most common digest.
current <- filter(clips,release=="current")
consensus <- list()
for (direction in c("left","right")) for (k in seq(10,40,5)) {
  z <- current[current$side==direction & current$length>=k,]
  values <- z[[paste0("k",k)]]
  unique_hash <- unique(values)
  n <- tabulate(match(values,unique_hash),length(unique_hash))
  first <- which.max(n)
  top <- unique_hash[first]
  names <- sort(unique(z$sample_id[values==top]),method="radix")
  consensus[[paste(direction,k)]] <- data.frame(side=direction,k,sha256=top,
       n_consensus=n[first],n_long_enough=length(values),n_sequences=length(n),
       n_samples=length(names),sample_ids=paste(names,collapse=","))
}
agreement <- bind_rows(consensus)
print(agreement[c("side","k","n_consensus","n_long_enough","n_sequences","n_samples")])
write_precise(strand_sites,file.path(tables,"recounted_cg.tsv.gz"))
write_precise(reads,file.path(tables,"puc19_reads.tsv.gz"))
write_precise(junctions,file.path(tables,"junction_reads.tsv"))
write_precise(agreement,file.path(tables,"clip_hashes.tsv"))
cat("Saved strand counts, alignment summaries and digests in",tables,"\n")
