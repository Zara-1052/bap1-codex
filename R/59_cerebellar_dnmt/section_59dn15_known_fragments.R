# 59_cerebellar_dnmt/section_59dn15_known_fragments.R
# Can we distinguish isolated, dispersed and consecutive protected CH sites?
# Unit: an artificial paired fragment with known CG calls on a known strand.
# Inputs: the original test design and PCG64 seed. No animal measurements.
# Outputs: 59_cerebellar_dnmt/raw/fixture.rds, expected_calls.tsv and fixture_seeds.tsv.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn15_known_fragments.R

source("59_cerebellar_dnmt/protected_seeds.R")
np <- reticulate::import("numpy",convert=FALSE)
rng <- np$random$default_rng(182716L)
template <- paste(array_from_file(rng$choice(as.list(c("A","C","G","T")),size=12000L)),collapse="")
stopifnot(nchar(template)==12000L)
protected_ch <- list(integer(),1L,c(1L,4L,7L),1:3)
observations <- expected <- list()
mate_length <- 125L

# 1. Make four different CH patterns on each strand with overlapping
# and non-overlapping mate pairs. Alternate protected calls by offset.
for (strand in 0:1) {
  sequence <- if (strand==0L) template else reverse_sequence(template)
  for (flag in 0:3) {
    id <- length(observations)+1L
    start <- 500L+flag*800L
    span <- if (flag%%2L) 220L else 280L
    original <- strsplit(substr(sequence,start+1L,start+span+1L),"",fixed=TRUE)[[1]]
    p <- 0:(span-1L)
    cytosine <- original[p+1L]=="C"
    cg <- cytosine & original[p+2L]=="G"
    ch <- which(cytosine & !cg & p<100L)
    measured <- cg & (p<mate_length | span-p<=mate_length)
    keep <- c(ch[protected_ch[[flag+1L]]+1L],which(measured & p%%2L==1L))
    # A reverse-strand C is opposite the G of a plus-strand dyad.
    genomic <- start+p[measured]
    position <- if (strand) nchar(sequence)-2L-genomic else genomic
    expected[[id]] <- data.frame(chrom="chr1",pos=position,strand,m=p[measured]%%2L,filter=flag,fragment=id)
    result <- original[seq_len(span)]
    result[cytosine & !seq_len(span) %in% keep] <- "T"
    converted <- paste(result,collapse="")
    observations[[id]] <- c(r1=substr(converted,1L,mate_length),
                    r2=reverse_sequence(substr(converted,span-mate_length+1L,span)))
  }
}

# 2. A duplicate, an incompatible mate pair and an ambiguous seed
# must not contribute any additional observations.
reads <- do.call(rbind,observations)
reads <- rbind(reads,reads[1,],c(reads[1,1],reads[8,2]),c(strrep("N",mate_length),reads[1,2]))
pairs <- data.frame(run="fixture",fragment=1:11,id=paste0("@test",1:11),r1=reads[,1],q1=strrep("I",mate_length),
                    r2=reads[,2],q2=strrep("I",mate_length),row.names=NULL)
seeds <- pair_seeds(pairs)
keys <- unique(na.omit(c(seeds$first,seeds$second)))
matches <- contig_seeds(keys,Biostrings::DNAString(template),"chr1")
placement <- seed_pairs(pairs,seeds,matches)
truth <- do.call(rbind,expected)
print(placement)
print(table(truth$strand,truth$filter))
stopifnot(nrow(truth)==121L,nrow(pairs)==11L)
write_precise(truth,file.path(dnmt_raw,"expected_calls.tsv"))
write_precise(matches,file.path(dnmt_raw,"fixture_seeds.tsv"))
saveRDS(list(template=template,pairs=pairs,positions=placement),file.path(dnmt_raw,"fixture.rds"))
cat("Saved",nrow(truth),"known calls before filtering in",dnmt_raw,"\n")
