# 29_position/section_29ps06_gene_directions.R
# How many genes show the average change in each collection, and how many show all three mark directions?
# Unit    one expressed gene in each K27 assay under position and sequence matching
# Inputs  29ps05 weighted shares by gene and library, 3,000 chromosome draws
# Outputs 29_position/tables/ pair_shares per-gene changes, joint direction indicators and proportions
# From research/R in mariner_env run
# Rscript 29_position/section_29ps06_gene_directions.R

library(data.table)
setDTthreads(1L)
source("29_position/pair_effects.R")
out <- position_root
draws <- readRDS(file.path(out,"chromosome_draws.rds"))
assays <- c("early","adult","me1","ac")
directions <- c("lower","higher")

# 29ps06.1  Preserve zeros and the actual number of samples per collection ----
# Compute paired column differences as a way to subtract
# group means. A collection with twice as many samples should
# contribute twice the mass to the overall difference.
for (stage in pair_stages) {
  prefix <- pair_prefix(stage)
  panel <- readRDS(paste0(prefix,"local.rds"))
  genes <- copy(panel$genes)
  genes[,weight:=panel$mass]
  tests <- list()
  for (mark in assays) {
    y <- panel$measurements[[mark]]
    s <- panel$meta[[mark]]
    change <- group_change(y)
    genes[,(mark):=change]
    collections <- split(seq_len(nrow(s)),as.character(s$collection))
    by_day <- vapply(collections,function(j) {
      stopifnot(identical(s$condition[j],rep(c("ctrl","mut"),each=length(j)/2)))
      group_change(y[,j,drop=FALSE])
    },numeric(nrow(genes)))
    size <- lengths(collections)
    stopifnot(max(abs(as.vector(by_day%*%size)/sum(size)-change))<1e-10)
    for (day in colnames(by_day)) genes[,(paste0(mark,"_",day)):=by_day[,day]]
    tests[[mark]] <- list(higher=change>0,lower=change<0,same=change==0,
                     higher_all=rowSums(by_day>0)==ncol(by_day),
                     lower_all=rowSums(by_day<0)==ncol(by_day))
  }
  print(genes[,.(name,adult,me1,ac)][1:5])
  print(genes[adult==0,.(id,name,adult)])

  # 29ps06.2  Enumerate the eight strict three-mark direction combinations ----
  # A tie in any one measurement cannot meet either of its
  # strict inequalities. Record these exclusions explicitly.
  for (a in directions) for (m in directions) for (z in directions) {
    pattern <- paste(a,m,z,sep="_")
    tests$adult_me1_ac[[pattern]] <- tests$adult[[a]] & tests$me1[[m]] & tests$ac[[z]]
  }
  combinations <- as.data.table(tests$adult_me1_ac)
  stopifnot(all(rowSums(combinations)==(genes$adult!=0 & genes$me1!=0 & genes$ac!=0)))
  write_precise(cbind(genes[,.(id,name)],combinations),paste0(prefix,"joint_flags.tsv.gz"))

  # 29ps06.3  Give both a count and a weighted frequency ----
  # Chromosome draws preserve all observations of a gene.
  # Frequencies are fractions of all 1,451 genes or their mass.
  rows <- list()
  denominator <- chromosome_totals(genes$weight,genes$chrom,draws)
  for (mark in names(tests)) for (pattern in names(tests[[mark]])) {
    flag <- tests[[mark]][[pattern]]
    boot <- chromosome_totals(genes$weight*flag,genes$chrom,draws)/denominator
    limits <- probability_limits(boot)
    rows[[length(rows)+1L]] <- data.table(marker=mark,direction=pattern,count=sum(flag),
            n=length(flag),proportion=mean(flag),weighted=sum(genes$weight*flag),chr_low=limits[1L],chr_high=limits[2L])
  }
  frequencies <- rbindlist(rows)
  print(frequencies[marker %in% c("adult","adult_me1_ac")])
  write_precise(frequencies,paste0(prefix,"frequencies.tsv"))
  write_precise(genes,paste0(prefix,"genes.tsv.gz"))
}
cat("Saved both fixed-gene direction summaries in",out,"\n")
