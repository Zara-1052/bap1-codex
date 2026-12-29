# verification/chromatin/check_28pr.R
# Analysis identity: exact primary records on the supplied candidates,
# including re-aligned mouse score, paired and vector flags. Require
# exact counts, 1e-13 absolute + 1e-14 relative for derived rates and
# round-tripped decimal estimates. Separately diagnose attempts to
# remap surviving hits back to their original positive categories.
# Working directory: research/R
# Rscript verification/chromatin/check_28pr.R

source("verification/chromatin/compare_tables.R")
source("shared/precision.R")
base <- "28_spike/tables"
out <- "verification/chromatin"
reference <- "../investigations/ub_composition/spike/results"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
old <- file.path(work,"scratch/opus/spike/bam")
new <- file.path(Sys.getenv("BAP1_SPIKE_REBUILD",file.path(Sys.getenv("TMPDIR",tempdir()),"spike_rebuilt")),"bam")
samtools <- file.path(work,"environments/mariner_env/bin/samtools")
t <- file.path(base,"competitive")
keys <- list(library_summary="library",species_counts_all_filters=c("library","species","margin_min","mapq_min"),
     species_counts_primary=c("library","species"),puc19_junction_reads="library",
     vector_local_mates=c("element","filter"))
rates <- c("mouse_concordant_rate","mouse_mapq30_rate","mouse_pairs_est","ecoli_dup_fraction",
    "ecoli_frag_median","ecoli_per_million_input","ecoli_pct_of_mouse","pairs_per_million_input",
    "pairs_per_Mb_per_million_input")
for (release in c("supplied","connected")) for (group in c("pilot","expansion")) {
  origin <- if (group=="pilot") reference else file.path(reference,group)
  for (sheet in names(keys)) {
    file <- paste0(sheet,".tsv")
    x <- fread(file.path(t,release,group,file),na.strings=c("NA",""))
    y <- fread(file.path(origin,file),na.strings=c("NA",""))
    compare_tables(paste0("28_",release,"_",group,"_",sheet),x,y,keys[[sheet]],
              intersect(names(y),rates),1e-13,1e-14)
  }
}

# Include every alignment field and optional tag, preserving duplicates
# while ignoring file headers and multithreaded BAM output order.
digest <- function(path) {
  command <- paste(shQuote(samtools),"view",shQuote(path),"| LC_ALL=C sort -S 256M | sha256sum")
  value <- system2("bash",c("-o","pipefail","-c",shQuote(command)),stdout=TRUE)
  stopifnot(is.null(attr(value,"status")),length(value)==1L)
  sub(" .*","",value)
}
sample <- fread(file.path(base,"input/libraries.tsv"))
results <- digests <- differences <- list()
for (lib in sample$library) {
  filenames <- paste0(lib,".",c("nonmouse","cand_mm10","vectors"),".bam")
  d <- data.table(library=lib,role=c("nonmouse","cand_mm10","vectors"),
        old=vapply(file.path(old,filenames),digest,character(1L)),
        new=vapply(file.path(new,filenames),digest,character(1L)))
  d[,same:=old==new]
  digests[[lib]] <- d
  score <- function(release,suffix="") readRDS(file.path(t,release,"scores",paste0(lib,suffix,".rds")))
  supplied <- score("supplied")
  connected <- score("connected")
  positive <- score("positive_check")
  stopifnot(identical(supplied,connected),identical(score("supplied",".vectors"),score("connected",".vectors")))
  # The second re-alignment back to the original candidate set has a
  # different starting point from the missing first 4M trimmed pairs.
  both <- merge(connected,positive,by="name",all=TRUE,suffixes=c("_old","_new"))
  stopifnot(!anyNA(both$contig_old))
  both[,lost:=is.na(contig_new)]
  both[,decision:=primary_ecoli_old!=fcoalesce(primary_ecoli_new,FALSE)]
  both[,different_mapping:=!lost & (contig_old!=contig_new | start_old!=start_new | end_old!=end_new |
           as_nonmouse_old!=as_nonmouse_new | mapq_old!=mapq_new)]
  both[,changed_species_hit:=retained_old!=fcoalesce(retained_new,FALSE) |
       (!lost & retained_old & retained_new & species_old!=species_new)]
  missing <- score("positive_check",".not_recovered")
  stopifnot(setequal(missing$name,both[lost==TRUE,name]))
  changes <- both[lost | decision | different_mapping | changed_species_hit,
      .(name,contig_old,start_old,end_old,contig_new,start_new,end_new,as_nonmouse_old,as_nonmouse_new,
        mapq_old,mapq_new,margin_old,margin_new,lost,different_mapping,decision,changed_species_hit)]
  if(nrow(changes)) differences[[lib]] <- cbind(library=lib,changes)
  results[[lib]] <- both[,.(library=lib,n=.N,dropped=sum(lost),altered=sum(different_mapping),
         calibration_changes=sum(decision),species_changes=sum(changed_species_hit),
         before=sum(primary_ecoli_old),after=sum(primary_ecoli_new,na.rm=TRUE))]
  cat(format(Sys.time()),lib,nrow(both),"pairs,",sum(both$decision),"calibration changes\n")
}
totals <- rbindlist(results)
files <- rbindlist(digests)
totals[sample,on="library",read_source:=i.read_source]
print(files[,.(n=.N,identical=sum(same)),by=role])
print(totals[,lapply(.SD,sum),by=read_source,.SDcols=c("n","dropped","altered","calibration_changes","species_changes")])
write_precise(totals,file.path(out,"28_alignment_effects.tsv"))
write_precise(rbindlist(differences),file.path(out,"28_changed_candidates.tsv.gz"))
write_precise(files,file.path(out,"28_mapping_receipts.tsv"))
stopifnot(all(files[role=="cand_mm10",same]))
cat("Each mouse re-alignment and all connected scores identical.\n")
