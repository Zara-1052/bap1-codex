# From research/R in mariner_env   Rscript verification/rna/check_63fg.R
# Retained local SAMs supply only selected reads. Rebuilding the
# three-contig index and rerunning complete pairs tests local placements,
# never false negatives among the missing reads or orphaned mates.
source("verification/rna/check_table.R")
source("63_chromatin_identity/candidate_mates.R")
source("shared/precision.R")
old <- "../reviews/opus_audit/genotype_sweep_chromatin"
new <- "63_chromatin_identity"
tables <- file.path(new,"tables")
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/opus/fastq_260812_bap1_locus")
screen <- read.delim(file.path(tables,"screen.tsv"))
jobs <- read.delim(file.path(old,"fastq_jobs_ordered.tsv"),header=FALSE,col.names=c("library","path"))
expected <- read.delim(file.path(old,"fastq_counts.tsv"))
expected$seconds <- NULL
x <- read.delim(file.path(tables,"fastq_counts.tsv"))
# Both rates are published to 5 significant digits. Test those digits
# exactly and retain unrounded numerator and denominator in 63g.
for (v in c("cre_per_10M","chrY_per_flank")) x[[v]] <- as.numeric(sprintf("%.5g",x[[v]]))
checks <- list(jobs=compare_sheet(screen[names(jobs)],jobs,"fastq_jobs_ordered"),
               counts=compare_sheet(x,expected,"fastq_counts",atol=0,rtol=0))
audit <- read.delim(file.path(tables,"fastq_mates.tsv"))
stopifnot(all(audit$excluded==0L),all(audit$raw==audit$old_raw),all(audit$collapsed==audit$old_collapsed))
lanes <- read.delim(file.path(tables,"fastq_lanes.tsv"))
cre <- aggregate(cre_any~library,lanes,sum)
stopifnot(identical(cre$library,x$library),all(cre$cre_any==c(154L,86L,211L)),
          setequal(unique(lanes$lane),paste0("23YY2FLT4:",4:5)),nrow(lanes)==6L)
dictionary <- read.delim(file.path(tables,"historical_patterns.tsv.gz"))
stopifnot(all(table(dictionary$region)[c("bap1","chrY","cre")]==2L*c(2330L,7126L,381L)),
          length(unique(dictionary$word))==19674L)
print(table(dictionary$region))

index <- file.path(tempdir(),"mini")
stopifnot(system2("bowtie2-build",c("-q","--threads",3L,file.path(tables,"screen_reference.fa"),index))==0L)
records <- changes <- impact <- list()
sorted <- function(lines) sort(lines[!startsWith(lines,"@")],method="radix")
for (lib in x$library) {
  src <- file.path(retained,lib)
  dest <- file.path(new,"alignments",lib)
  for (name in c("hits_R1.fq","hits_R2.fq","full.bowtie2.log")) {
    pair <- tools::md5sum(file.path(c(src,dest),name))
    records[[paste(lib,name)]] <- data.frame(library=lib,file=name,rows=length(readLines(file.path(src,name))),
          same=pair[1]==pair[2],stringsAsFactors=FALSE)
  }
  bam <- function(dir) sorted(system2("samtools",c("view",file.path(dir,"full.bam")),stdout=TRUE))
  original <- bam(src)
  regenerated <- bam(dest)
  records[[paste(lib,"bam")]] <- data.frame(library=lib,file="full.bam records",rows=length(original),
                                            same=identical(original,regenerated))
  reads <- candidate_mates(file.path(src,"mini.sam"))
  paired_files(reads,file.path(tempdir(),"pairs"),trim=FALSE)
  sam <- file.path(tempdir(),"repeat.sam")
  args <- c("-p",3L,"--local","--no-unal","-x",index,
            "-1",file.path(tempdir(),"pairs_R1.fq"),"-2",file.path(tempdir(),"pairs_R2.fq"),"-S",sam)
  stopifnot(system2("bowtie2",args)==0L)
  pairs <- subset(reads$pairs,both)
  old_hits <- sorted(readLines(file.path(src,"mini.sam")))
  old_hits <- old_hits[sub("\t.*","",old_hits) %in% pairs$name]
  new_hits <- sorted(readLines(sam))
  records[[paste(lib,"mini")]] <- data.frame(library=lib,file="mini.sam complete pairs",rows=length(old_hits),
                                             same=identical(old_hits,new_hits))
  # Keep every change. Compare mapping and pair selection separately.
  # The original CASAVA header after each query name and unselected reads
  # are unavailable when rebuilding the untrimmed read stream from SAM.
  repeated <- candidate_mates(sam)
  ids <- match(pairs$name,repeated$pairs$name)
  b <- repeated$pairs[ids,]
  retain <- c("name","both","use","bp_1","bp_2","cre","cre_any")
  records[[paste(lib,"selections")]] <- data.frame(library=lib,file="local candidate and Cre decisions",
    rows=nrow(pairs),same=all(vapply(retain,function(v) identical(pairs[[v]],b[[v]]),TRUE)))
  summarize_hits <- function(lines) {
    z <- as.data.frame(t(vapply(strsplit(lines,"\t",fixed=TRUE),function(x) x[1:9],character(9))))
    names(z) <- c("id","flag","chr","pos","mapq","cigar","mate","mpos","tlen")
    z$first <- bitwAnd(as.integer(z$flag),64L)>0L
    z$all <- lines
    z
  }
  old_data <- summarize_hits(old_hits)
  new_data <- summarize_hits(new_hits)
  comparison <- merge(old_data,new_data,by=c("id","first"),all=TRUE,suffixes=c("_old","_new"))
  different <- subset(comparison,is.na(all_old) | is.na(all_new) | all_old!=all_new)
  different$all_old <- different$all_new <- NULL
  different$library <- rep(lib,nrow(different))
  changes[[lib]] <- different
  # Trace any selection changes into the regenerated full genome BAM.
  absent <- pairs$name[is.na(ids) | (!is.na(ids) & !b$use)]
  novel <- setdiff(subset(repeated$pairs,use)$name,pairs$name)
  fields <- strsplit(regenerated,"\t",fixed=TRUE)
  names <- vapply(fields,"[","",1L)
  flags <- as.integer(vapply(fields,"[","",2L))
  affected <- names %in% absent
  repeated_cre <- sort(repeated$pairs$name[repeated$pairs$cre])
  impact[[lib]] <- data.frame(library=lib,original=sum(pairs$use),replayed=sum(repeated$pairs$use),
    lost=length(absent),added=length(novel),changed_cre=length(setdiff(pairs$name[pairs$cre],repeated_cre))+
      length(setdiff(repeated_cre,pairs$name[pairs$cre])),
    lost_full_genome_records=sum(affected),lost_mapped=sum(affected & bitwAnd(flags,4L)==0L),
    lost_ids=paste(absent,collapse=","))
  if (!identical(old_hits,new_hits)) {
    cat("Changed records",lib,length(setdiff(old_hits,new_hits)),"\n")
    print(head(setdiff(old_hits,new_hits),1))
    print(head(setdiff(new_hits,old_hits),1))
  }
}
records <- do.call(rbind,records)
write_precise(records,"verification/rna/63fg_alignments.tsv")
print(records)
write_checks(do.call(rbind,checks),"verification/rna/63fg.tsv")
differences <- do.call(rbind,changes)
write_precise(differences,"verification/rna/63fg_mini_changes.tsv")
print(with(differences,table(chr_old,chr_new,useNA="ifany")))
print(aggregate(as.numeric(mapq_old)~library,differences,max))
impact <- do.call(rbind,impact)
write_precise(impact,"verification/rna/63fg_mini_impact.tsv")
print(impact)
# Keep selection and coordinate differences as failures in the saved
# table. Independently check every later step from retained local hits.
stopifnot(all(records$same[records$file %in% c("hits_R1.fq","hits_R2.fq","full.bowtie2.log","full.bam records")]),
          all(impact$added==0L),all(impact$changed_cre==0L),all(impact$lost_mapped==0L),
          all(impact$lost_full_genome_records==2L*impact$lost))
