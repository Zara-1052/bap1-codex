# 65_histones/03_adult/section_65p2_whole_chromosomes.R
# Do peak area and boundaries support the same library and fragment class?
# Unit    One autosomal record on chr11 or chr19, then a file-library score.
# Inputs  65o coverage, 65n read-count matches, 65n2 sheet order.
# Outputs 65_histones/03_adult/tables/{identity_chr11_19,identity_best,
#         variants_chr11_19,control_swap}.tsv and peaks_chr11_19.tsv.gz.
# From research/R in mariner_env run
# Rscript 65_histones/03_adult/section_65p2_whole_chromosomes.R

source("shared/precision.R")
source("65_histones/03_adult/pileup_agreement.R")
out <- "65_histones/03_adult/tables"
sheets <- read.delim(file.path(out,"sheets.tsv"))
map <- read.delim(file.path(out,"readcount_map.tsv"))
libraries <- read.delim(file.path(out,"libraries.tsv"))
data.table::setDTthreads(1L)

# 1. This is a separate population from the 500 sampled peaks.
# Read-count assignment identifies the expected library. All same-mark
# candidates are included in the duplicate-retaining height comparison.
libraries <- libraries[order(match(libraries$mark,unique(sheets$mark)),libraries$public_name),]
files <- file.path(out,"pileups",paste0(libraries$run,".rds"))
coverage <- pileup_rows(lapply(files,readRDS),"control")
coverage$public <- libraries$public_name[match(coverage$run,libraries$run)]
file_key <- function(x) paste(x$mark,x$sid,sep="_")
coverage$own <- coverage$run==map$count_assigned_run[match(file_key(coverage),file_key(map))]
coverage$split <- coverage$n_pieces>1L
coverage$c4 <- coverage$auc
coverage$c5 <- coverage$maxsig
coverage$variant[coverage$variant=="all_dup_q30"] <- "q30"
stopifnot(!anyNA(coverage$own),all(coverage$own | coverage$variant=="all_dup"))
own <- subset(coverage,own)
write_precise(own,file.path(out,"peaks_chr11_19.tsv.gz"))
print(with(own,table(variant,split)))

# 2. A peak formed from one positive block should have a total area
# close to the sum over the reported interval. Merged SEACR features
# can omit low blocks. Exclude subtraction-split rows for this test.
# The boundary test asks whether depth drops to zero just outside
# both ends and remains nonzero at every base inside the interval.
measure <- function(prefix,reported,observed) {
  d <- agreement(reported,observed)
  d$n_pos <- NULL
  names(d) <- paste0(prefix,c("_n","_exact","_within10","_median","_sd_log2"))
  d
}
tag <- function(d) d[1,c("mark","sid","run","public","variant","own")]
height <- function(d) cbind(tag(d),measure("c5",d$c5,d$mx))
area <- function(d) {
  single <- !d$split & d$contig
  all <- measure("c4_all",d$c4,d$sm)
  one <- measure("c4_single",d$c4[single],d$sm[single])
  cbind(height(d),all,one,edge_n=sum(!d$split),edge_both_zero=sum(!d$split & d$edge),
        edge_and_contig=sum(single & d$edge))
}
score <- function(d,method) {
  key <- paste(d$run,d$sid,d$variant)
  groups <- split(d,factor(key,levels=unique(key)))
  do.call(rbind,lapply(groups,method))
}
unfiltered <- subset(coverage,variant=="all_dup")
identity <- score(unfiltered,height)
variants <- score(own,area)
print(subset(variants,mark=="H3K27me3" & sid=="P60mut2",
             c(variant,c5_exact,c5_median,c4_single_median,edge_and_contig,edge_n)))
write_precise(identity,file.path(out,"identity_chr11_19.tsv"))
write_precise(variants,file.path(out,"variants_chr11_19.tsv"))

# 3. As in the independent review, compare the best height match and
# runner-up with the read-count map. The two July 2024 controls have
# the same genotype and date. Swapping them tests a possible ambiguity.
winner <- function(x) {
  d <- x[order(x$c5_sd_log2),]
  expected <- map$count_assigned[match(file_key(d)[1],file_key(map))]
  data.frame(mark=d$mark[1],sid=d$sid[1],pileup_best=d$public[1],
      sd=d$c5_sd_log2[1],gap=d$c5_sd_log2[2]-d$c5_sd_log2[1],
      exact=d$c5_exact[1],n=d$c5_n[1],readcount=expected,agree=expected==d$public[1])
}
decisions <- do.call(rbind,lapply(split(identity,file_key(identity)),winner))
swap <- subset(identity,mark=="H2AK119ub" & sid %in% c("P51ctrl1","P51ctrl2") &
                         public %in% c("H2AK119ubLateCtrl3","H2AK119ubLateCtrl4"))
print(swap[c("sid","public","c5_exact","c5_n","c5_sd_log2")])
print(with(decisions,table(mark,agree)))
write_precise(decisions,file.path(out,"identity_best.tsv"))
write_precise(swap,file.path(out,"control_swap.tsv"))
cat("Saved",nrow(identity),"independent identity checks and",nrow(variants),"class checks in",out,"\n")
