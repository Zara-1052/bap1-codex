# 17_introns/section_17c_full_overlap.R
# Historical sensitivity. Does requiring 100% overlap retain most intronic pairs?
# Unit    Pair assigned by featureCounts to one intronic gene tenth
# Inputs  17a SAF intervals and 14 indexed adult BAM files from the lab
# Outputs 17_introns/tables/intron_{sense,opposite}* and raw featureCounts logs
# From research/R in cleave on EC2 run   Rscript 17_introns/section_17c_full_overlap.R

suppressPackageStartupMessages(library(Rsamtools))
out <- "17_introns/tables"
counts_dir <- "17_introns/featureCounts"
dir.create(counts_dir,recursive = TRUE,showWarnings = FALSE)
saf <- file.path(out,"intron.saf")
regions <- read.delim(file.path(out,"intron_regions.tsv.gz"))
binary <- "/home/ubuntu/miniconda3/envs/cleave/bin/featureCounts"
bam_dir <- "/data2/rs_256/rnaseq/mouse/aligned"
chromosomes <- read.delim("/data2/codex/work/reference_data/mm10.fa.fai",header = FALSE)
autosomes <- paste0("chr",1:19)
threads <- 1L

# 17c.1  Use the same library order and chromosome definitions throughout
m <- read.delim("10_rna/tables/public_rnaseq_biology.tsv")
adult <- m[m$stage == "adult", ]
adult <- adult[order(adult$condition,adult$public_name), ]
adult$bam <- file.path(bam_dir,paste0(adult$public_name,"_Aligned.sortedByCoord.out.bam"))
stopifnot(nrow(adult) == 14L, !anyDuplicated(adult$bam),all(file.exists(paste0(adult$bam,".bai"))))
records <- lapply(seq_len(nrow(adult)),function(i) {
  bam <- adult$bam[i]
  index <- idxstatsBam(bam)
  stopifnot(all(index$seqlength[match(autosomes,index$seqnames)] ==
                  chromosomes[[2]][match(autosomes,chromosomes[[1]])]))
  data.frame(sample = adult$public_name[i],accession = adult$accession[i],source = bam,
             mapped = sum(index$mapped),size = file.size(bam))
})
write.table(do.call(rbind,records),file.path(out,"intron_bam.tsv"),sep = "\t",row.names = FALSE,quote = FALSE)

# 17c.2  Reproduce the historical full-overlap request on both orientations
# Require paired-end counting, both mates mapped, maximum mate MAPQ >=30
# and no split alignments. The full-overlap option also penalizes soft clips.
# See 17b for the aligned-base definition and 17d for the diagnostic comparison.
strands <- c(sense = 2L,opposite = 1L)
for (orientation in names(strands)) {
  raw <- file.path(counts_dir,paste0("intron_",orientation,".tsv"))
  if (file.exists(raw)) stop("Choose a fresh counts_dir before repeating ",raw)
  arguments <- c("-p","--countReadPairs","-B","-Q","30","-s",strands[[orientation]],
                 "--nonSplitOnly","--fracOverlap","1","-F","SAF","-a",saf,
                 "--tmpDir",tempdir(),"-T",threads,"-o",raw,adult$bam)
  cat(binary,paste(arguments,collapse = " "),"\n")
  status <- system2(binary,shQuote(arguments))
  if (status != 0L) stop("featureCounts exit ",status,"  ",orientation)
  count_table <- read.delim(raw,comment.char = "#",check.names = FALSE)
  qc <- read.delim(paste0(raw,".summary"),check.names = FALSE)
  stopifnot(identical(names(count_table)[-(1:6)],adult$bam),identical(names(qc)[-1],adult$bam))
  names(count_table)[-(1:6)] <- names(qc)[-1] <- adult$public_name
  totals <- colSums(count_table[adult$public_name])
  stopifnot(all(totals == as.numeric(qc[qc$Status == "Assigned",adult$public_name])),
            !anyDuplicated(count_table$Geneid), setequal(regions$GeneID,count_table$Geneid))
  count_table <- count_table[match(regions$GeneID,count_table$Geneid), ]
  stopifnot(all(count_table$Length == regions$length))
  result <- cbind(regions,count_table[adult$public_name])
  readr::write_tsv(result,file.path(out,paste0("intron_",orientation,".tsv.gz")),num_threads = 1)
  readr::write_tsv(qc,file.path(out,paste0("intron_",orientation,"_qc.tsv")),num_threads = 1)
  cat(orientation,sum(totals),"assigned pairs\n")
}
