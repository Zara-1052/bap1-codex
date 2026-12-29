# 90_genotype/section_90k_exon_depth.R
# How strongly would a recombined transcript challenge the adult labels?
# Unit  one adult sample, its aligned exonic bases and STAR junction counts
# Inputs  vM10 exons from 90h, 12b sample table, 14 STAR BAMs, junctions and logs
# Outputs  90_genotype/tables/star_* plus the historical label failure
# Working directory  research/R. Rscript 90_genotype/section_90k_exon_depth.R

source("90_genotype/rna_words.R")
lab <- "/data2/rs_256/rnaseq/mouse/aligned"
sam <- "/data2/codex/work/environments/mariner_env/bin/samtools"
out <- "90_genotype/tables"
exons <- fread(file.path(out,"probes/bap1_exons_vM10.tsv"))
samples <- fread("12_splicing/tables/bap1_deletion_per_library.tsv")
dna_recombined <- .78
libs <- samples$sample
system2(sam,"--version")

# 90k.1  Preserve an earlier string comparison failure ----------------------
# With lexical comparisons no exon name can be both at least "6" and at
# most "12". This makes the floxed length zero. Use integer exon numbers.
bed <- exons[,.(chrom,start0,end,exon)]
bed[,previous:=as.character(exon)>="6" & as.character(exon)<="12"]
bed[,floxed:=as.integer(exon) %between% c(6L,12L)]
print(bed)
intervals <- file.path(out,"star_exons.bed")
fwrite(bed[,.(chrom,start0,end,exon)],intervals,col.names=FALSE,sep="\t")

# 90k.2  Count only aligned bases at mapping quality 255 -------------------
# bedcov -j excludes CIGAR D and N. The STAR aligner's unique mappings
# have MAPQ 255. Overlapping mates count twice for this depth comparison.
read_depth <- function(id) {
    bam <- file.path(lab,paste0(id,"_Aligned.sortedByCoord.out.bam"))
    command <- paste(shQuote(sam),"bedcov -Q 255 -j",shQuote(intervals),shQuote(bam))
    d <- fread(cmd=command,header=FALSE,col.names=c("chrom","start0","end","exon","bases"))
    if (!identical(d$exon,bed$exon) || any(d$start0!=bed$start0 | d$end!=bed$end)) stop(id," exon key changed")
    d[,`:=`(library=id,length=end-start0,floxed=bed$floxed,previous=bed$previous)]
    d
}
example <- read_depth("RNAseqLateCtrl6")
print(example)
counts <- rbindlist(c(list(example),lapply(setdiff(libs,"RNAseqLateCtrl6"),read_depth)))
aggregate_family <- function(x,flag) {
    x[,.(floxed_bases=sum(bases[get(flag)]),other_bases=sum(bases[!get(flag)]),
         floxed_len=sum(length[get(flag)]),other_len=sum(length[!get(flag)])),by=library]
}
failed <- aggregate_family(counts,"previous")
corrected <- aggregate_family(counts,"floxed")
stopifnot(all(failed$floxed_len==0L),all(corrected$floxed_len>0L))
write_precise(failed,file.path(out,"star_historical_string_labels.tsv"))
write_precise(counts,file.path(out,"star_aligned_bases.tsv"))

# 90k.3  Reference a ratio of base sums in the other controls --------------
# The exon lengths cancel between libraries. In contrast, 12b reports a
# ratio of per-base depths, with no division by a control reference.
corrected[,ctrl:=grepl("Ctrl",library)]
corrected[,`:=`(ratio=floxed_bases/other_bases,
               depth_ratio=(floxed_bases/floxed_len)/(other_bases/other_len),
               ref_floxed=sum(floxed_bases[ctrl])-ctrl*floxed_bases,
               ref_other=sum(other_bases[ctrl])-ctrl*other_bases)]
corrected[,retention:=ratio/(ref_floxed/ref_other)]
print(corrected[,.(library,depth_ratio,ratio,retention)])
write_precise(corrected,file.path(out,"star_depth.tsv"))

# 90k.4  Read STAR's independent junction assignment -----------------------
# STAR gives the first and last intronic bases in one-based coordinates.
# Count annotated and unannotated splice events. Preserve a zero when
# no record appears at the requested boundary.
junctions <- data.table(pair=c("5_13","5_6","12_13"),
                left=exons$end[c(5,5,12)]+1L,right=exons$start0[c(13,6,13)])
read_star <- function(id) {
    prefix <- file.path(lab,paste0(id,"_"))
    raw <- fread(paste0(prefix,"SJ.out.tab"),header=FALSE)
    hits <- raw[V1=="chr14",.(left=V2,right=V3,unique=V7,multi=V8)]
    z <- hits[junctions,on=.(left,right)]
    if (anyDuplicated(z$pair)) {print(z);stop(id)}
    z[is.na(unique),`:=`(unique=0L,multi=0L)]
    log <- readLines(paste0(prefix,"Log.final.out"))
    input <- grep("Number of input reads",log,value=TRUE)
    data.table(library=id,sj5_13_unique=z$unique[1],sj5_13_multi=z$multi[1],
               sj5_6_unique=z$unique[2],sj12_13_unique=z$unique[3],
               input_pairs=as.integer(sub(".*[|]","",input)))
}
observed <- rbindlist(lapply(libs,read_star))
observed[,ctrl:=grepl("Ctrl",library)]

# 90k.5  Probability of observing no skip in a heterozygous control --------
# Relative transcript stability is inferred from the labelled mutants.
# The DNA recombination fraction is borrowed from a separate cohort.
# Treat the observed canonical count as fixed for the Poisson model.
mutant_odds <- observed[ctrl==FALSE,sum(sj5_13_unique)/sum(sj5_6_unique)]
stability <- mutant_odds*(1-dna_recombined)/dna_recombined
het_odds <- stability*(dna_recombined/2)/(1-dna_recombined/2)
observed[,`:=`(mutant_odds=mutant_odds,het_odds=het_odds,
               p_zero_if_het=exp(-het_odds*sj5_6_unique),
               p_zero_if_mut=exp(-mutant_odds*sj5_6_unique))]
print(observed[ctrl==TRUE,.(library,sj5_6_unique,sj5_13_unique,p_zero_if_het,p_zero_if_mut)])
write_precise(observed,file.path(out,"star_junctions.tsv"))
cat("Saved STAR counts, depth controls and junction probabilities in",out,"\n")
