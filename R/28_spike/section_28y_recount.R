# 28_spike/section_28y_recount.R
# Can a second pass over the retained alignments recover the counts
# and explain how masking and score choices affect the date estimate?
# Unit: one candidate pair per original query and one vector mate.
# Inputs: original BAMs, prefix receipts, 28n expansion roster, 28o2
# mask and the connected 28r counts for the final side-by-side check.
# Outputs: tables/recount/ library totals, date-by-filter effects,
# identity checks, vector boundaries and the alternative mask results.
# Working directory: research/R
# Rscript 28_spike/section_28y_recount.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
root <- "28_spike/tables"
out <- file.path(root,"recount")
dir.create(out,showWarnings=FALSE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
bam <- file.path(work,"scratch/opus/spike/bam")
roster <- fread(file.path(root,"input/expansion_libraries.tsv"),colClasses=list(character="collection_date"))
historical_mask <- fread(file.path(root,"reference/bridged_mask.tsv"))
simple_union <- fread(file.path(root,"reference/ecoli_mask.tsv"))
connected <- file.path(root,"competitive/connected")
libraries <- species <- vectors <- differences <- decisions <- list()

# 28y.1  Use a second calculation based directly on SAM fields ----
# The original BAM keeps both query sequences. Unmapped reads need
# that length because their CIGARs cannot supply it. Refuse duplicate
# read roles. Both reads can be unmapped in the counter-alignment.
decode <- function(bam) {
  what <- c("qname","flag","rname","pos","mapq","cigar","seq")
  z <- Rsamtools::scanBam(bam,param=Rsamtools::ScanBamParam(what=what,tag="AS"))[[1L]]
  score <- z$tag[["AS"]]
  if (is.null(score)) score <- rep(NA_integer_,length(z$flag))
  data.table(q=z$qname,f=z$flag,contig=as.character(z$rname),s=z$pos-1L,
        mq=z$mapq,cigar=z$cigar,L=Biostrings::width(z$seq),AS=score)
}
pair_index <- function(d) {
  i <- which(bitwAnd(d$f,64L)>0L)
  j <- which(bitwAnd(d$f,128L)>0L)
  stopifnot(length(i)==length(j),length(i)*2L==nrow(d),
          !anyDuplicated(d$q[i]),!anyDuplicated(d$q[j]))
  other <- j[match(d$q[i],d$q[j])]
  if(anyNA(other)) stop("No second mate for ",d$q[i[is.na(other)][1L]])
  list(i=i,j=other)
}
# Read operations that consume reference positions. Check endpoints
# independently of 28r's CIGAR width and the row's template length.
aligned_ends <- function(d) {
  lengths <- GenomicAlignments::cigarOpTable(d$cigar)
  d$s+rowSums(lengths[,c("M","D","N","=","X"),drop=FALSE])
}
mask_hit <- function(start,end,mask) {
  overlap <- rep(FALSE,length(start))
  for (i in seq_len(nrow(mask))) overlap <- overlap | (start<mask$end[i] & end>mask$start[i])
  overlap
}
for (idx in seq_len(nrow(roster))) {
  r <- roster[idx]
  lib <- r$library
  files <- file.path(bam,lib)
  nm <- decode(paste0(files,".nonmouse.bam"))[bitwAnd(f,0x904L)==0L]
  mate <- pair_index(nm)
  a <- nm[mate$i]
  b <- nm[mate$j]
  stopifnot(all(a$contig==b$contig),all(bitwAnd(nm$f,2L)>0L))
  n <- data.table(q=a$q,contig=a$contig,start=pmin(a$s,b$s),end=pmax(aligned_ends(a),aligned_ends(b)),
                  mapq=pmin(a$mq,b$mq),nonmouse_score=a$AS+b$AS)
  mo <- decode(paste0(files,".cand_mm10.bam"))[bitwAnd(f,0x900L)==0L]
  mate <- pair_index(mo)
  mo[,mapped:=bitwAnd(f,4L)==0L]
  values <- ifelse(mo$mapped,mo$AS,-.6-.6*mo$L-1)
  total <- data.table(q=mo$q[mate$i],mouse_score=values[mate$i]+values[mate$j],
                      aligned=as.integer(mo$mapped[mate$i])+as.integer(mo$mapped[mate$j]))
  stopifnot(setequal(n$q,total$q))
  n[total,on="q",c("margin","n_aligned"):=list(nonmouse_score-i.mouse_score,i.aligned)]
  n[,pass:=mapq>=30L & margin>=12]
  n[,species:=fcase(grepl("^yeast_",contig),"yeast",grepl("^fly_",contig),"fly",
                    contig=="ecoli_MG1655","ecoli",default=contig)]
  species[[lib]] <- n[,.(library=lib,pairs_recount=sum(pass)),by=species]

  # 28y.2  Count before and after each exclusion ----
  # The primary and all variants remove the recorded mask except
  # nomask. The unbridged union is a separate reconstruction of the
  # written padding alone, included to quantify the missing merge step.
  d <- n[contig=="ecoli_MG1655"]
  d[,inmask:=mask_hit(start,end,historical_mask)]
  d[,union_mask:=mask_hit(start,end,simple_union)]
  d[,primary:=pass & !inmask]
  d[,coordinate:=as.numeric(start)*1e7+end]
  flags <- Rsamtools::scanBam(paste0(files,".mouse_sub.bam"),
                   param=Rsamtools::ScanBamParam(what="flag"))[[1L]]$flag
  proper <- bitwAnd(flags,0x904L)==0L & bitwAnd(flags,66L)==66L
  count <- scan(file.path(work,"scratch/opus/spike/logs",paste0(lib,".counts.tsv")),what="",quiet=TRUE)
  stopifnot(count[1L]==lib,nrow(n)==as.numeric(count[4L]))
  trim <- as.integer(count[2L])
  sub <- as.integer(count[3L])
  libraries[[lib]] <- data.table(library=lib,run=r$run,date=r$collection_date,
       genotype=if(grepl("Mut",lib))"mut" else "ctrl",mark=sub("Late.*$","",lib),
       n_trim=trim,n_sub=sub,n_conc_sub=sum(proper),mouse=sum(proper)/sub*trim,ecoli_all_concordant=nrow(d),
       primary=sum(d$primary),margin0=sum(d$mapq>=30 & d$margin>=0 & !d$inmask),
       strict_no_mm10=sum(d$mapq>=30 & d$n_aligned==0 & !d$inmask),nomask=sum(d$pass),
       mapq0=sum(d$margin>=12 & !d$inmask),primary_unique=uniqueN(d[primary==TRUE,coordinate]),
       unbridged=sum(d$pass & !d$union_mask))

  # 28y.3  Recount junctions from individual pUC19 mates ----
  local <- decode(paste0(files,".vectors.bam"))[bitwAnd(f,0x904L)==0L & contig=="pUC19"]
  end <- aligned_ends(local)
  left <- grepl("^[1-9][0-9]+S",local$cigar)
  right <- grepl("[A-Z=][1-9][0-9]+S$",local$cigar)
  vectors[[lib]] <- data.table(library=lib,left_237_clip10_recount=sum(local$s==237L & left),
                             right_309_clip10_recount=sum(end==309L & right))

  # Verify the retained query-level decisions without discarding a
  # failed match, even when the total across the library agrees.
  earlier <- readRDS(file.path(connected,"scores",paste0(lib,".rds")))
  j <- match(n$q,earlier$name)
  stopifnot(!anyNA(j),length(j)==nrow(earlier))
  agree <- n$start==earlier$start[j] & n$end==earlier$end[j] & n$contig==earlier$contig[j] &
       n$mapq==earlier$mapq[j] & n$nonmouse_score==earlier$as_nonmouse[j] &
       n$margin==earlier$margin[j] & n$n_aligned==earlier$mouse_mates_aligned[j] &
       n$pass==earlier$retained[j]
  k <- match(d$q,earlier$name)
  agreement <- d$inmask==earlier$masked[k] & d$primary==earlier$primary_ecoli[k]
  if (!all(agree) || !all(agreement)) {
    print(head(n[which(!agree)]))
    print(head(d[which(!agreement)]))
    stop("Candidate disagreement in ",lib)
  }
  decisions[[lib]] <- data.table(library=lib,queries=length(j),ecoli=length(k),mask_mismatches=sum(!agreement),
                            candidate_mismatches=sum(!agree),concordant=sum(proper))
  cat(format(Sys.time()),lib,nrow(d),"bacterial candidate pairs,",sum(d$primary),"retained\n")
}

# 28y.4  Apply historical and alternate counts to each calendar date ----
counts <- rbindlist(libraries)
write_precise(counts,file.path(out,"spike_recount_libraries.tsv"))
write_precise(rbindlist(decisions),file.path(out,"query_checks.tsv"))
variants <- c("primary","margin0","strict_no_mm10","nomask","mapq0","primary_unique","unbridged")
for (variant_id in variants) {
  counts[,ratio:=log2(mouse/get(variant_id))]
  differences[[variant_id]] <- counts[,.(variant=variant_id,n_ctrl=sum(genotype=="ctrl"),
      n_mut=sum(genotype=="mut"),diff=mean(ratio[genotype=="mut"])-mean(ratio[genotype=="ctrl"])),by=.(mark,date)]
}
ratios <- rbindlist(differences)
baseline <- ratios[variant=="primary",.(mark,date,original=diff)]
comparison <- merge(ratios,baseline,by=c("mark","date"))
comparison[,delta:=diff-original]
print(comparison[,.(effect=mean(diff),shift=mean(delta)),by=.(mark,variant)])
write_precise(ratios,file.path(out,"spike_recount_date_differences.tsv"))
write_precise(comparison,file.path(out,"filter_effects.tsv"))
record <- fread(file.path(connected,"expansion/species_counts_primary.tsv"))[,.(library,species,pairs)]
calls <- merge(rbindlist(species),record,by=c("library","species"),all=TRUE)
calls[,diff:=pairs_recount-pairs]
old <- fread(file.path(connected,"expansion/puc19_junction_reads.tsv"))
setnames(old,c("left_237_clip10","right_309_clip10"),c("left_237_clip10_orig","right_309_clip10_orig"))
junctions <- merge(rbindlist(vectors),old,by="library",all=TRUE)
write_precise(calls,file.path(out,"spike_recount_species.tsv"))
write_precise(junctions,file.path(out,"spike_recount_junctions.tsv"))
cat("Saved independent recounts in",out,"\n")
