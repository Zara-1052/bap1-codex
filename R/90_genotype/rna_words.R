# 90_genotype/rna_words.R
# Exact word matches for the two RNA marker assays. Preserve strand and
# the zero-based starting position of every word until assigning reads.
suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
reverse_complement <- function(x)
    as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(x)))
words <- function(sequence,k) {
    if (nchar(sequence)<k) return(character())
    starts <- seq_len(nchar(sequence)-k+1L)
    substring(sequence,starts,starts+k-1L)
}
both_strands <- function(x) unique(c(x,reverse_complement(x)))
