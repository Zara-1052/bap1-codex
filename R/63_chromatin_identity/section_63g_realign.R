# 63_chromatin_identity/section_63g_realign.R
# Do the 260812 libraries carry Bap1 core fragments after whole-genome realignment?
# Unit    One surviving candidate read name, then a proper template.
# Inputs  63f screen and local-hit SAMs, original Bowtie2 mm10 index and logs for total pairs.
# Outputs 63_chromatin_identity/alignments/ and tables/{fastq_counts,fastq_lanes,fastq_mates}.tsv.
# From research/R in mariner_env run   Rscript 63_chromatin_identity/section_63g_realign.R

source("shared/precision.R")
source("63_chromatin_identity/candidate_mates.R")
source("63_chromatin_identity/locus_windows.R")
source("63_chromatin_identity/bap1_fragments.R")
source("63_chromatin_identity/mate_quality.R")
out <- "63_chromatin_identity/tables"
screen <- read.delim(file.path(out,"screen.tsv"))
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
retained <- file.path(work,"retained/opus/fastq_260812_bap1_locus")
index <- Sys.getenv("BAP1_LAB_BT2","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10")
alignments <- "63_chromatin_identity/alignments"
regions <- rbind(locus_windows[1:4,],data.frame(region="chrY",chrom="chrY",start=700000L,end=1400000L))
available <- subset(screen,source!="absent")
available$initial <- file.path(ifelse(available$source=="realigned",alignments,retained),available$library)
data.table::setDTthreads(1L)
print(subset(screen,source=="absent",library))

# 1. A Cre hit needs at least 50 aligned query bases and MAPQ 10 in
# either mate. For genomic evidence both mates must survive trimming.
example <- available[grepl("_i18_",available$library),]
if (nrow(example)) {
  i18 <- candidate_mates(file.path(example$initial,"mini.sam"))
  print(with(i18$pairs,table(lane,both,use)))
  print(head(subset(i18$pairs,!use)))
}
selected <- lanes <- mate_tests <- counts <- list()
for (i in seq_len(nrow(available))) {
  library <- available$library[i]
  initial <- available$initial[i]
  target <- file.path(alignments,library)
  dir.create(target,recursive=TRUE,showWarnings=FALSE)
  result <- candidate_mates(file.path(initial,"mini.sam"))
  pairs <- result$pairs
  selected[[library]] <- data.frame(library=library,pairs)
  lanes[[library]] <- aggregate(cbind(both,use,cre,cre_any)~lane,data=pairs,FUN=sum)
  lanes[[library]]$library <- library
  paired_files(result,file.path(target,"hits"))

  # 2. Local hits that are ambiguous elsewhere in mm10 can fail a
  # genome-wide MAPQ threshold. Use the original end-to-end settings.
  sam <- file.path(tempdir(),paste0(library,".sam"))
  bam <- file.path(target,"full.bam")
  args <- c("-p",3L,"--dovetail","--phred33","-x",index,
            "-1",file.path(target,"hits_R1.fq"),"-2",file.path(target,"hits_R2.fq"),"-S",sam)
  cat(library,"realigning",sum(pairs$use),"of",nrow(pairs),"names\n")
  stopifnot(system2("bowtie2",args,stderr=file.path(target,"full.bowtie2.log"))==0L,
            system2("samtools",c("sort","-@2","-o",bam,sam))==0L,
            system2("samtools",c("index",bam))==0L)

  # 3. Keep the complete input denominator separate from the surviving
  # candidates. The denominator is supplied by the local Bowtie2 log.
  log <- readLines(file.path(initial,"mini.bowtie2.log"))
  total <- as.integer(sub(" .*","",grep("^[0-9]+ reads;",log,value=TRUE)))
  stopifnot(length(total)==1L,total>=nrow(pairs))
  row <- data.frame(library=library,total_pairs=total,prefilter_pairs=nrow(pairs),
                    realigned_pairs=sum(pairs$use),cre_pairs=sum(pairs$cre),
                    cre_per_10M=sum(pairs$cre)/total*1e7,flowcell_lane=pairs$lane[1])
  for (k in seq_len(nrow(regions))) {
    value <- count_templates(bam,regions[k,])
    row[[paste0("frag_",regions$region[k])]] <- value["raw"]
    row[[paste0("col_",regions$region[k])]] <- value["collapsed"]
  }
  # This screen uses the first observed lane for historical comparison.
  # The complete lane table also includes pairs from lane 5.
  row$chrY_per_flank <- row$col_chrY/(row$col_Ldist+row$col_prom+row$col_R)
  counts[[library]] <- row
  alignment <- data.frame(library=library,path=bam)
  mate_tests[[library]] <- rbind(both_mates(alignment,"chr14",regions),
                                 both_mates(alignment,"chrY",regions))
}
summary_counts <- do.call(rbind,counts)
print(summary_counts[c("library","total_pairs","cre_pairs","frag_core","col_core")])
write_precise(summary_counts,file.path(out,"fastq_counts.tsv"))
write_precise(do.call(rbind,lanes),file.path(out,"fastq_lanes.tsv"))
write_precise(do.call(rbind,mate_tests),file.path(out,"fastq_mates.tsv"))
write_precise(do.call(rbind,selected),file.path(out,"fastq_selections.tsv.gz"))
cat("Saved assignments, lane table and counts to",out,"\n")
