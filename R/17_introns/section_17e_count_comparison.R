# 17_introns/section_17e_count_comparison.R
# Does counting only aligned blocks recover the directly observed pairs?
# Unit    One gene tenth for one animal and RNA orientation
# Inputs  17b primary tallies, 17c historical strict counts and 17d direct checks
# Outputs 17_introns/tables/intron_check.tsv.gz and intron_pairs_check.tsv.gz
# From research/R run   Rscript 17_introns/section_17e_count_comparison.R

out <- "17_introns/tables"
read_counts <- function(name) read.delim(file.path(out,paste0("intron_",name,".tsv.gz")))
direct <- read_counts("direct")
historical <- list(sense = read_counts("sense"),opposite = read_counts("opposite"))
aligned <- list(sense = read_counts("pairs_sense"),opposite = read_counts("pairs_opposite"))
samples <- grep("^RNAseq",names(historical$sense),value = TRUE)

# 17e.1  Which rule caused the first disagreement?
# Retrieve the historical and revised counts for each sampled region.
# An absent SAF key has zero eligible sequence and contributes zero pairs.
lookup <- function(table, gene_tenth, sample) {
  idx <- match(gene_tenth,table$GeneID)
  col <- match(sample,names(table))
  stopifnot(!anyNA(col),!anyDuplicated(table$GeneID))
  # Convert counts only, so mixed annotation fields cannot coerce the matrix.
  result <- as.matrix(table[samples])[cbind(idx,match(sample,samples))]
  result[is.na(idx)] <- 0L
  result
}
direct$featureCounts <- direct$aligned <- NA_integer_
for (orientation in c("sense","opposite")) {
  take <- direct$direction == orientation
  id <- paste(direct$gid[take],direct$decile[take],sep = "_")
  sample <- direct$sample[take]
  direct$featureCounts[take] <- lookup(historical[[orientation]],id,sample)
  direct$aligned[take] <- lookup(aligned[[orientation]],id,sample)
}
direct$difference <- direct$direct - direct$featureCounts
ordered <- c("gid","symbol","strand","sample","direction","decile","direct","featureCounts","difference")
readr::write_tsv(direct[ordered],file.path(out,"intron_check.tsv.gz"),num_threads = 1)
print(head(subset(direct,difference != 0)))
cat(sum(direct$difference != 0),"unequal under full overlap,",sum(direct$direct != direct$aligned),
    "unequal using aligned blocks\n")
stopifnot(all(direct$difference >= 0),all(direct$direct == direct$aligned))
# The htslib column label corresponds to the rule in the archived comparison.
# Here those values come from the independent R chromosome scan in 17b.
comparison <- direct[ordered]
comparison$htslib <- direct$aligned
readr::write_tsv(comparison,file.path(out,"intron_pairs_check.tsv.gz"),num_threads = 1)

# 17e.2  Quantify loss across every oriented tenth of all fourteen animals
recovery <- list()
for (orientation in c("sense","opposite")) {
  original <- historical[[orientation]]
  primary <- aligned[[orientation]]
  stopifnot(identical(original$GeneID,primary$GeneID))
  x <- as.matrix(original[samples])
  y <- as.matrix(primary[samples])
  stopifnot(all(x <= y))
  recovery[[orientation]] <- data.frame(orientation,sample = samples,historical = colSums(x),
    aligned = colSums(y),difference = colSums(y-x),retained_fraction = colSums(x) / colSums(y))
  cat(orientation,sum(x),"full overlap versus",sum(y),"aligned,",round(100*sum(x)/sum(y),3),"% retained\n")
}
write.table(do.call(rbind,recovery),file.path(out,"intron_filter_recovery.tsv"),
            sep = "\t",quote = FALSE,row.names = FALSE)
