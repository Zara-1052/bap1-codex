# 29_marker/section_29m01_other_marks.R
# Do the reported H3K27me1 increases coincide with other histone marks?
# Unit    One autosomal RefSeq union in the historical adult H3K27me1 test.
# Inputs  29c03–05 coding and annotation tables, 27f mask, mm10 FASTA,
#         four lab sample sheets, individual peaks and eight consensus BEDs.
# Outputs 29_marker/tables/marker_regions.tsv.gz and source and support tables.
# From research/R in mariner_env run
# Rscript 29_marker/section_29m01_other_marks.R

library(data.table)
setDTthreads(1L)
source("29_marker/peak_coverage.R")
source("27_esc/window_features.R")
out <- "29_marker/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
coding <- "29_coding/tables"
hidden_dir <- "27_esc/tables/regions/hidden"
fasta <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
lab <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir")
sheets <- file.path(lab,"DPA/samplesheets")
released <- file.path(lab,"Func_annotation_v2/subtracted_bedfiles/consensus/Epi")
arm_size <- c(adult=4L,ac=5L,ub=6L,ub4=4L)
examples <- c("Reck","Plxnb1","Elovl2","Syt1")

# 29m01.1  Keep the original tested union and its sign ----
# A region can have several gene names. The original tested coordinates,
# including the unshifted left boundary, identify it uniquely in 29c03.
# The two tails use the reported mutant minus control sign at FDR < .05.
all_regions <- fread(file.path(coding,"coding_references.tsv.gz"),na.strings="NA")
tested <- all_regions[reported==TRUE]
annotation <- fread(file.path(coding,"h3k27me1_autosomes.tsv.gz"),na.strings="NA")
stopifnot(all(annotation$tested),!anyDuplicated(tested,by=coordinates),
          !anyDuplicated(annotation,by=coordinates),nrow(annotation)==nrow(tested))
links <- annotation[tested,on=coordinates,which=TRUE]
unmatched <- tested[is.na(links)]
if (nrow(unmatched)) {
  print(head(unmatched))
  stop("Reported coordinates absent from annotation")
}
regions <- cbind(tested,annotation[links,.(both_unique,M25_gene,M25_id,both_multi,neither_annotation)])
stopifnot(!anyDuplicated(regions$id),all(regions$chrom %in% autos),
          all(touching(regions,regions)==1L),all(regions$gene_bp==regions$end-regions$start),
          all(regions$up==(regions$FDR<.05 & regions$Fold>0)),
          all(regions$down==(regions$FDR<.05 & regions$Fold<0)))
regions[,class:=fifelse(up,"gain",fifelse(down,"loss","other"))]
regions[,ln_bp:=log(gene_bp)]
regions[,ln_transcripts:=log(n_tx)]
regions[,coding:=as.numeric(coding_member)]
cat(nrow(all_regions)-nrow(tested),"unreported unions outside this comparison\n")

# 29m01.2  Compare sequence and visibility on these exact spans ----
# A long interval has more chances to intersect a peak. GC, CpG density
# and hidden sequence may also affect detection. As in 29c08, count CpGs
# by cytosine position and let the last guanine lie one base outside.
sequence_counts <- list()
for (chr in autos) {
  rows <- which(regions$chrom==chr)
  x <- regions[rows]
  windows <- GenomicRanges::GRanges(chr,IRanges::IRanges(x$start+1L,x$end+1L))
  extended <- Rsamtools::scanFa(fasta,param=windows)
  actual <- Biostrings::subseq(extended,start=1L,width=x$gene_bp)
  mask <- readRDS(file.path(hidden_dir,paste0(chr,".rds")))
  sequence_counts[[chr]] <- data.table(row=rows,id=x$id,
    hidden=hidden_bases(mask,x$start,x$end),
    gc=as.integer(Biostrings::letterFrequency(actual,"CG")),
    cg=Biostrings::vcountPattern("CG",extended,fixed=TRUE),
    unresolved=as.integer(Biostrings::letterFrequency(actual,"N")))
}
counts <- rbindlist(sequence_counts)[order(row)]
stopifnot(identical(counts$id,regions$id),all(counts$hidden+counts$unresolved<=regions$gene_bp))
for (field in c("hidden","gc","cg","unresolved")) regions[,(field):=counts[[field]]/gene_bp]
print(regions[,.(n=.N,unique_genes=sum(both_unique),bp=median(gene_bp),
                 hidden=median(hidden),gc=median(gc),cg=median(cg)),by=class])
write_precise(counts,file.path(out,"sequence_counts.tsv.gz"))

# 29m01.3  Inspect one library roster and one locus ----
# 'adult' is H3K27me3 here. 'ub4' uses the four-replicate v3 sheets.
# Preserve the exact file set before inferring any support rule.
panels <- list()
for (tag in names(mark_files)) {
  suffix <- if (tag=="ub4") "_v3" else ""
  stem <- mark_files[[tag]]
  path <- file.path(sheets,paste0(stem,"samples_instance",suffix,".csv"))
  s <- fread(path)[order(Condition,Replicate)]
  stopifnot(!anyDuplicated(s,by=c("Condition","Replicate")),all(file.exists(s$Peaks)),
            setequal(s$Condition,genotypes),all(table(s$Condition)==arm_size[[tag]]))
  if (tag=="ub4") stopifnot(all(s$Replicate %in% 3:6))
  panels[[tag]] <- s[,.(mark=tag,group=Condition,sheet=path,SampleID,Replicate,Peaks,
                         consensus=file.path(released,paste0(stem,"_",Condition,suffix,".bed")))]
}
roster <- rbindlist(panels)
files <- sort(unique(c(roster$sheet,roster$consensus,roster$Peaks)),method="radix")
sources <- data.table(path=files,size=file.size(files),sha=fingerprint(files))
write_precise(sources,file.path(out,"marker_region_sources.tsv"))
write_precise(roster,file.path(out,"peak_roster.tsv"))
mutant_ac <- read_panel(roster,"ac","mut")
reck <- regions[M25_gene=="Reck"]
print(cbind(reck[,.(id,chrom,start,end,class,Fold,FDR)],
            covered_loci(reck,mutant_ac$archived[chrom %in% autos],"ac_mut")))

# 29m01.4  Count the overlaps with the posted files and inspect their support ----
# The 29a7 reconstruction merges adjacent bases supported by >=2
# libraries, then keeps stretches of at least 150 bp. A different
# result motivates testing rosters, length cutoffs and masks in 29m02–04.
audit <- list()
for (tag in names(mark_files)) for (gt in genotypes) {
  panel <- read_panel(roster,tag,gt)
  archived <- panel$archived
  prefix <- paste(tag,gt,sep="_")
  regions <- cbind(regions,covered_loci(regions,archived[chrom %in% autos],prefix))
  thresholds <- if (tag %in% c("ub","ub4")) 2:3 else 2L
  for (threshold in thresholds) {
    candidate <- shared_bases(panel$libraries,threshold)
    present <- posted(candidate,archived)
    audit[[length(audit)+1L]] <- data.table(mark=tag,group=gt,sheet=panel$records$sheet[1L],
      consensus=panel$records$consensus[1L],files=length(panel$libraries),required=threshold,
      reported=nrow(archived),rebuilt=nrow(candidate),exact=sum(present),
      identical=all(present) && nrow(archived)==nrow(candidate))
  }
}
for (gt in genotypes) for (ub_set in c("ub","ub4")) {
  tracks <- paste(c("adult","ac",ub_set),gt,sep="_")
  regions <- cbind(regions,three_marks(regions,paste(ub_set,gt,sep="_"),tracks))
}
print(regions[M25_gene %in% examples,.(M25_gene,id,class,Fold,FDR,
                                       adult_mut_any,ac_mut_any,ub_mut_any,ub4_mut_any)])
reconstruction <- rbindlist(audit)
print(reconstruction[,.(mark,group,required,reported,rebuilt,exact)])
write_precise(reconstruction,file.path(out,"marker_consensus_audit.tsv"))
write_precise(regions,file.path(out,"marker_regions.tsv.gz"))
cat("Saved all three response classes and released peak measurements in",out,"\n")
