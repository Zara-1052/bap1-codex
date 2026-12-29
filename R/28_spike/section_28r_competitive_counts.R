# 28_spike/section_28r_competitive_counts.R
# Are the non-mouse molecules sufficiently specific to support a
# mouse to E. coli calibration? Which depend on the exclusion mask?
# Unit: one candidate query-name pair, or one local vector hit.
# Inputs: 28n sample identities, 28o–o2 reference masks, 28p mouse
# re-alignment of every retained candidate and 28q mouse depth estimates.
# Outputs: tables/competitive/ every score, mask, length and vector
# decision, then library and species totals for the two sample sets.
# Working directory: research/R
# Rscript 28_spike/section_28r_competitive_counts.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_spike/alignment_scores.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
replay <- Sys.getenv("BAP1_SPIKE_REBUILD",file.path(Sys.getenv("TMPDIR",tempdir()),"spike_rebuilt"))
# The connected calculation starts at the surviving non-mouse and
# vector hits. Re-align every paired candidate to mouse. A separate
# diagnostic maps the surviving positives back to their first reference.
# A positive-only rerun cannot recover the excluded raw prefix.
method <- Sys.getenv("BAP1_SPIKE_ALIGNMENTS","connected")
stopifnot(method %in% c("connected","supplied","positive_check"))
original <- file.path(work,"scratch/opus/spike/bam")
bam <- if (method=="positive_check") file.path(replay,"bam") else original
mouse_bam <- if (method=="supplied") original else file.path(replay,"bam")
root <- "28_spike/tables"
out <- file.path(root,"competitive",method)
dir.create(file.path(out,"scores"),recursive=TRUE,showWarnings=FALSE)
samples <- fread(file.path(root,"input/libraries.tsv"),colClasses=list(character="collection_date"))
prefix <- fread(file.path(root,"input/prefix_receipts.tsv"))
mouse <- fread(file.path(root,"mouse/mouse_depths.tsv"))
size <- fread(file.path(root,"reference/nonmouse_contigs.tsv"))
size[,species:=species_group(contig)]
species_bp <- size[,.(size_bp=sum(size_bp)),by=species]
mask <- fread(file.path(root,"reference/bridged_mask.tsv"))
union_mask <- fread(file.path(root,"reference/ecoli_mask.tsv"))
minimum_mapq <- 30L
minimum_margin <- 12L
margins <- c(0,6,12,24)
populations <- list(pilot=fread(file.path(root,"input/pilot_libraries.tsv"))$library,
                   expansion=fread(file.path(root,"input/expansion_libraries.tsv"))$library)
library_counts <- species <- junctions <- elements <- standards <- list()

for (lib in samples$library) {
  path <- file.path(bam,lib)
  # 28r.1  Join candidates and mouse scores by complete read name ----
  # Reordered names are common after collation. Each side contributes
  # one pair even when one or both mouse mates have no alignment.
  nonmouse <- read_spike_alignments(paste0(path,".nonmouse.bam"))
  candidates <- nonmouse_pairs(nonmouse)
  mouse_hits <- read_spike_alignments(file.path(mouse_bam,paste0(lib,".cand_mm10.bam")))
  aligned <- mouse_scores(mouse_hits)
  missing <- candidates[!aligned,on="name"]
  extras <- aligned[!candidates,on="name"]
  receipt <- prefix[library==lib]
  # In the positive-only diagnostic a repeat mapping can lose a hit.
  # Expose each failed name and keep its mouse alignment in the audit.
  if (method=="positive_check") {
    saveRDS(extras,file.path(out,"scores",paste0(lib,".not_recovered.rds")))
    stopifnot(nrow(candidates)+nrow(extras)==receipt$candidate_pairs)
  }
  if (nrow(missing) || nrow(aligned)!=receipt$candidate_pairs ||
      (method!="positive_check" && nrow(extras))) {
    print(head(missing))
    print(head(extras))
    stop("Check the candidate denominator in ",lib)
  }
  pairs <- merge(candidates,aligned,by="name")
  pairs[,margin:=as_nonmouse-as_mouse]
  pairs[,species:=species_group(contig)]
  pairs[,masked:=masked_fragments(pairs,mask)]
  pairs[,union_masked:=masked_fragments(pairs,union_mask)]
  pairs[,retained:=mapq>=minimum_mapq & margin>=minimum_margin]
  pairs[,primary_ecoli:=species=="ecoli" & retained & !masked]
  stopifnot(!anyNA(pairs$retained),!any(pairs$union_masked & !pairs$masked))
  if (lib==samples$library[1L]) print(pairs[1:4,.(contig,start,end,mapq,as_nonmouse,as_mouse,
                                            margin,masked,primary_ecoli)])
  saveRDS(pairs,file.path(out,"scores",paste0(lib,".rds")))

  # 28r.2  Retain the four score margins and the stricter negative control ----
  # The species comparison is before masking. The calibration below
  # removes every qualifying E. coli fragment touching the mask.
  per_species <- pairs[,.(margin_min=c(as.character(margins),"mouse_unaligned",as.character(minimum_margin)),
         mapq_min=c(rep(0L,length(margins)+1L),minimum_mapq),
         pairs=c(vapply(margins,function(k)sum(margin>=k),integer(1)),
                 sum(mouse_mates_aligned==0L),sum(retained))),by=species]
  species[[lib]] <- cbind(library=lib,per_species)
  e <- pairs[species=="ecoli"]
  good <- e[retained==TRUE]
  coordinates <- c("start","end")
  unmasked <- good[masked==FALSE]
  inputs <- receipt$n_R1
  denominators <- mouse[library==lib]
  estimate <- denominators$mouse_pairs_est
  n <- nrow(good)
  u <- uniqueN(good,by=coordinates)
  library_counts[[lib]] <- data.table(library=lib,input_pairs=inputs,name_mismatches=receipt$name_mismatches,
     trimmed_pairs=receipt$trimmed_pairs,candidate_pairs=nrow(candidates),
     mouse_sub_pairs=receipt$mouse_sub_pairs,mouse_concordant_rate=denominators$mouse_concordant_rate,
     mouse_mapq30_rate=denominators$mouse_mapq30_rate,mouse_pairs_est=estimate,
     ecoli_pairs_all=nrow(e),ecoli_pairs=n,ecoli_unique=u,ecoli_pairs_masked=nrow(unmasked),
     ecoli_unique_masked=uniqueN(unmasked,by=coordinates),ecoli_dup_fraction=1-u/max(n,1L),
     ecoli_frag_median=median(good$end-good$start),ecoli_per_million_input=1e6*n/inputs,
     ecoli_pct_of_mouse=100*n/estimate)
  standards[[lib]] <- data.table(library=lib,all_ecoli=nrow(e),primary=nrow(unmasked),
       no_mask=n,union_only=sum(!good$union_masked),unique_primary=uniqueN(unmasked,by=coordinates),
       unique_union=uniqueN(good[union_masked==FALSE],by=coordinates),
       no_mouse_hit=e[mapq>=30 & !masked,sum(mouse_mates_aligned==0L)],
       margin0=sum(e$mapq>=30 & e$margin>=0 & !e$masked),mapq0=sum(e$margin>=12 & !e$masked))

  # 28r.3  Count separate local alignments of vector mates ----
  # The two clipped pUC19 boundaries are evaluated independently.
  # A read may overlap a junction region without satisfying either clip.
  hits <- vector_sites(read_spike_alignments(paste0(path,".vectors.bam")))
  saveRDS(hits,file.path(out,"scores",paste0(lib,".vectors.rds")))
  junctions[[lib]] <- hits[,.(library=lib,left_237_clip10=sum(left_237_clip10),
                   right_309_clip10=sum(right_309_clip10),overlap_237_309=sum(overlap_237_309))]
  elements[[lib]] <- hits[,.(library=lib,filter=c("all","mapq10","aligned50"),
      mates=c(.N,sum(mapq>=10),sum(aligned_bases>=50L))),by=.(element=contig)]
  cat(format(Sys.time()),lib,nrow(candidates),"candidates and",nrow(unmasked),"calibration pairs\n")
}

# 28r.4  Restore the pilot and expanded study as separate populations ----
# The same pilot H2AK119ub pair is reused. Preserve their two different
# orders for later simulation, with exactly one measurement per sample.
summary <- rbindlist(library_counts)
summary[samples,on="library",c("mark","genotype","collection_date","sex"):=
           list(i.mark,i.genotype,i.collection_date,i.sex)]
all_species <- rbindlist(species)
primary <- all_species[margin_min==as.character(minimum_margin) & mapq_min==minimum_mapq]
primary[species_bp,on="species",size_bp:=i.size_bp]
primary[summary,on="library",input_pairs:=i.input_pairs]
primary[,pairs_per_million_input:=1e6*pairs/input_pairs]
primary[,pairs_per_Mb_per_million_input:=pairs_per_million_input/(size_bp/1e6)]
stopifnot(!anyNA(primary))
vector <- rbindlist(elements)
clipped <- rbindlist(junctions)
exclusions <- rbindlist(standards)
exclusions[,removed_by_bridge:=union_only-primary]
write_precise(exclusions,file.path(out,"alternate_masks.tsv"))
for (study in names(populations)) {
  libraries <- populations[[study]]
  folder <- file.path(out,study)
  dir.create(folder,showWarnings=FALSE)
  library_summary <- summary[match(libraries,library)]
  selected <- vector[library %in% libraries & mates>0L]
  wide <- dcast(selected,element+filter~library,value.var="mates",fill=0L)
  write_precise(library_summary,file.path(folder,"library_summary.tsv"))
  write_precise(all_species[library %in% libraries],file.path(folder,"species_counts_all_filters.tsv"))
  write_precise(primary[library %in% libraries],file.path(folder,"species_counts_primary.tsv"))
  write_precise(wide,file.path(folder,"vector_local_mates.tsv"))
  write_precise(clipped[library %in% libraries],file.path(folder,"puc19_junction_reads.tsv"))
  print(library_summary[,.(library,candidate_pairs,ecoli_pairs_masked,mouse_pairs_est)])
  cat("Saved",method,study,"candidate, vector and calibration counts in",folder,"\n")
}
