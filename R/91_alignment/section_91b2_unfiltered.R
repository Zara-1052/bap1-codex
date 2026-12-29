# 91_alignment/section_91b2_unfiltered.R
# Which samples include alignments outside the laboratory proper-pair rule?
# Unit  mapped and unmapped records per labeled alignment, not pairs
# Inputs  sorted GST, RING1B and P12 H2AK119ub BAMs and their indexes
# Outputs  91_alignment/tables/{mapping_totals,s48_headers,s48_quality}.tsv
# Working directory  research/R. Rscript 91_alignment/section_91b2_unfiltered.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
out <- "91_alignment/tables"
root <- "/data2/rs_256/workdir/aligned.aug10/sorted"
sam <- "/data2/codex/work/environments/mariner_env/bin/samtools"
sets <- c(list.files(root,"(GST-MeCP2|RING1B).*_aligned_reads[.]bam$"),
          file.path("P12",list.files(file.path(root,"P12"),"H2AK119ub.*_aligned_reads[.]bam$")))
tags <- c("S47ctrl1","S48mut1")

# 91b2.1  Inspect the full set before choosing the unusual library ---------
# idxstats reports both placed and unplaced unmapped records. Include
# the terminal asterisk row. Its depth does not contribute to peak counts.
depth <- function(path) {
    a <- fread(cmd=paste(shQuote(sam),"idxstats",shQuote(file.path(root,path))),
               header=FALSE,col.names=c("chrom","size","mapped","unmapped"))
    stopifnot(tail(a$chrom,1)=="*")
    data.table(path,mapped=sum(a$mapped),unmapped=sum(a$unmapped),
               placed_unmapped=sum(a$unmapped[a$chrom!="*"]))
}
library_counts <- rbindlist(lapply(sets,depth))
print(library_counts[unmapped>0L])
write_precise(library_counts,file.path(out,"mapping_totals.tsv"))

# 91b2.2  Did the two neighboring libraries receive the same filter? --------
# Compare program history and the precise number of MAPQ >=15 primary
# mapped records with and without SAM bit 2. Preserve the fractional half
# as well as the integer truncation printed in the verifier's shell log.
alignments <- fread(file.path(out,"alignments.tsv"))
pair <- alignments[lib %in% paste0("MeCP2adult_",tags)]
programs <- rbindlist(lapply(seq_len(nrow(pair)),function(i) {
    header <- system2(sam,c("view","--no-PG","-H",shQuote(pair$path[i])),stdout=TRUE)
    data.table(lib=pair$lib[i],record=grep("^@PG",header,value=TRUE))
}))
print(programs[,.(lib,command=substr(record,1,100))])
qc <- rbindlist(lapply(pair$lib,function(id) fread(file.path(out,"bam",paste0(id,".tsv")))))
qc[,`:=`(any_div2=q15_primary/2,proper_div2=q15_proper/2,
        any_floor=q15_primary%/%2L,proper_floor=q15_proper%/%2L,
        relative_size=q15_primary/q15_proper,missed=input-proper_primary)]
print(qc[,.(lib,missed,q15_primary,q15_proper,any_div2,proper_div2,relative_size)])
write_precise(programs,file.path(out,"s48_headers.tsv"))
write_precise(qc,file.path(out,"s48_quality.tsv"))
cat("Saved independent library-size checks in",out,"\n")
