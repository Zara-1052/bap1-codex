# 67_snp_blocks/section_67q3_genome_scan.R
# Is chr8 the only detectable genotype-linked region under the verifier's genome-wide definition?
# Unit    A tested animal at an autosomal Mb, with genotype labels shuffled jointly across the genome.
# Inputs  67q independent classifications and 67h animal groups.
# Outputs 67_snp_blocks/genome/{historical,ratio}/{genome_scan_tests.tsv.gz,measurements.tsv.gz,
#         permutation_min.tsv,draws.rds,carrier_table.tsv.gz,depth_ties.tsv,probabilities.tsv.gz}.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67q3_genome_scan.R

source("shared/precision.R")
source("shared/formats.R")
source("67_snp_blocks/review_calls.R")
source("67_snp_blocks/carrier_tests.R")
out <- Sys.getenv("SNP_SCAN_OUTPUT","67_snp_blocks/genome")
animals <- read.delim("67_snp_blocks/tables/animals.tsv")
count <- 200L
seed <- 7L
minimum <- 8L
data.table::setDTthreads(1L)

# 1. One global descending depth sort, then the first observation
# for each animal in a window. This is different from sorting each
# Mb separately at ties. An ambiguous observation counts as a
# noncarrier here, whereas 67q2 omitted it from the pair comparison.
key <- function(x) paste(x$chrom,x$mb,sep=":")
for (version in c("historical","ratio")) {
  folder <- file.path(out,version)
  calls <- read.delim(file.path(folder,"genome_window_calls.tsv.gz"))
  keep <- subset(calls,genotype %in% c("ctrl","mut") & call!="unmeasured")
  keep <- keep[decreasing_depth(keep$nn),]
  ids <- c("animal","chrom","mb")
  chosen <- !duplicated(keep[ids])
  tie_id <- c(ids,"nn")
  tied <- duplicated(keep[tie_id]) | duplicated(keep[tie_id],fromLast=TRUE)
  ties <- data.frame(keep[tied,],chosen=chosen[tied])
  print(table(ties$chosen,ties$call))
  write_precise(ties,file.path(folder,"depth_ties.tsv"))
  d <- keep[chosen,]
  d$car <- as.integer(d$call=="carrier")
  write_precise(d,file.path(folder,"measurements.tsv.gz"))

  # 2. Use all observed positions, leaving cells without a measured
  # representative missing. The eight-per-group requirement is
  # re-evaluated separately under every label permutation.
  keys <- unique(d[c("chrom","mb")])
  keys <- keys[order(keys$chrom,keys$mb,method="radix"),]
  columns <- sort(unique(d$animal),method="radix")
  carriers <- matrix(NA_integer_,nrow(keys),length(columns),dimnames=list(key(keys),columns))
  carriers[cbind(match(key(d),key(keys)),match(d$animal,columns))] <- d$car
  status <- animals$genotype[match(columns,animals$animal)]
  stopifnot(all(status %in% c("ctrl","mut")),sum(!is.na(carriers))==nrow(d))
  print(table(status,carriers["chr8:61",],useNA="always"))
  write_precise(data.frame(keys,carriers),file.path(folder,"carrier_table.tsv.gz"))

  # 3. Reinitialize the same random stream for the arithmetic variant.
  # For each permutation compare the minimum eligible two-sided
  # Fisher P with every observed P, with ties and a plus-one adjustment.
  assignments <- label_draws(status,count,seed)
  colnames(assignments) <- columns
  scan <- test_carriers(carriers,status=="mut",assignments,minimum)
  results <- data.frame(keys,scan$observed,row.names=NULL)
  names(results)[7:8] <- c("p","fwer_perm")
  print(summary(scan$min_p))
  print(table(results$chrom,results$fwer_perm<.05,useNA="ifany"))
  outside <- subset(results,chrom!="chr8" & is.finite(p))
  print(head(outside[order(outside$p),],10))
  write_precise(results,file.path(folder,"genome_scan_tests.tsv.gz"))
  write_precise(data.frame(draw=seq_len(count),historical=scan$min_p,integer=scan$min_exact),
                file.path(folder,"permutation_min.tsv"))
  write_precise(scan$probabilities,file.path(folder,"probabilities.tsv.gz"))
  saveRDS(list(observed=status,labels=assignments,tables=scan$table_codes),file.path(folder,"draws.rds"))

  # 4. Evaluate the same family using the exact integer configuration
  # probabilities in 67i, without numerical separation of equal tails.
  exact <- data.frame(results,exact_p=scan$exact_p,exact_adjusted=scan$adjusted_exact)
  exact$changed <- with(exact,fwer_perm!=exact_adjusted)
  exact$crossed <- with(exact,(fwer_perm<.05)!=(exact_adjusted<.05))
  print(table(exact$changed,exact$crossed,useNA="ifany"))
  write_precise(exact,file.path(folder,"integer_sensitivity.tsv.gz"))
  cat(version,sum(is.finite(results$p)),"tested windows saved in",folder,"\n")
}
