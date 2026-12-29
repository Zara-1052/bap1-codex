# Rscript verification/contacts/check_97g0104.R from research/R
# The original 38 releases store 12–13 significant digits. Keep the
# 1e-10 point allowance for means and 1e-9 for intervals. Check all
# identities, decimal strata, side assignments and directions exactly.
source("verification/contacts/compare.R")
source("shared/formats.R")
tables <- "97_gene_discussion/tables"
old <- "../investigations/gene_contacts/results"
read <- function(name,folder=tables) fread(file.path(folder,name),na.strings="NA")
archive <- function(name) as.data.table(read_parquet(file.path(old,paste0(name,".parquet"))))
checks <- list()
ranks <- read("gene_ranks.tsv.gz")
positions <- read("positions.tsv.gz")
groups <- archive("scale_genes")[mass=="equal" & local=="ac20"]
weights <- archive("scale_weights")[reference %in% c("ac20","P21ratio")]
weights[,side:=fcase(within>0,"high",within<0,"low",default="middle")]
checks$positions <- check_columns(positions,weights[,.(chrom,gene,start,ranking=reference,side)],
                                 "all local tails",c("ranking","chrom","start","gene"))
for (label in c("ac20","P21ratio")) {
  expected <- groups[,.(gene,positions=bins,fifth=get(paste0(label,"_q")),mean_signal=get(label))]
  checks[[label]] <- check_columns(ranks[ranking==label],expected,paste(label,"gene assignment"),
    "gene",tolerance=1e-12,exact=c("positions","fifth"))
}
# Compute the profile for every gene and pool independently using the
# released H measurements and signed positional weights.
measured <- archive("grid")
pools <- read("gene_pools.tsv.gz")
keys <- c("chrom","start","gene")
for (label in unique(pools$ranking)) {
  x <- weights[reference==label]
  i <- measured[x,on=keys,which=TRUE]
  stopifnot(!anyNA(i),!anyDuplicated(i))
  d <- cbind(x,measured[i,paste0("H",0:15),with=FALSE])
  means <- lapply(0:15,function(j) {
    d[,.(offset=j,overall=mean(get(paste0("H",j))),
          high=mean(get(paste0("H",j))[side=="high"]),
          low=mean(get(paste0("H",j))[side=="low"])),by=gene]
  })
  ref <- rbindlist(means)
  ref[,local_gap:=high-low]
  checks[[paste(label,"pools")]] <- check_columns(pools[ranking==label],ref,paste(label,"gene and pool"),
              c("gene","offset"),tolerance=1e-10)
}
levels <- read("fifth_levels.tsv")
samples <- read("fifth_samples.tsv.gz",old)[local==gene_rank & local %in% c("ac20","P21ratio") &
              quantity %in% c("all_H","high_H","low_H","difference_H")]
samples[,condition:=ifelse(grepl("ctrl",sample_id),"control","mutant")]
samples[,stage:=ifelse(grepl("P12",sample_id),"P12","adult")]
means <- dcast(samples,local+fifth+genes+stage+condition~quantity,value.var="mean",fun.aggregate=base::mean)
setnames(means,c("local","all_H","high_H","low_H","difference_H"),c("ranking","overall","high","low","local_gap"))
checks$levels <- check_columns(levels,means,"between and within means",
   c("ranking","fifth","stage","condition"),tolerance=1e-10,exact="genes")
changes <- read("changes.tsv")
record <- read("scale_fifths.tsv",old)[gene_rank==local & mass=="equal" & mark=="H" &
   local %in% c("ac20","P21ratio") & fifth>0,
   .(ranking=local,contrast=paste0("fifth",fifth),stage,estimate=mean,lo=pool_lo,hi=pool_hi)]
between <- read("scale_change.tsv",old)[scope=="all" & reference %in% c("ac20","P21ratio") &
  scale=="between" & statistic=="contrast" & mark=="H",
  .(ranking=reference,contrast="between",stage,estimate,lo=sample_lo,hi=sample_hi)]
non_top <- samples[fifth== -1L & quantity=="difference_H" & stage=="adult" & condition=="mutant"]
non_top <- unique(non_top[,.(local,P12,P12_lo,P12_hi,adult,adult_lo,adult_hi,
                             interaction,interaction_lo,interaction_hi)])
others <- rbindlist(lapply(c("P12","adult","interaction"),function(label)
   non_top[,.(ranking=local,contrast="other",stage=label,estimate=get(label),
              lo=get(paste0(label,"_lo")),hi=get(paste0(label,"_hi")))]))
checks$changes <- check_columns(changes,rbind(record,between,others),"pool estimates",
    c("ranking","contrast","stage"),tolerance=1e-9)
local <- read("local_amounts.tsv")
reference <- read("contrast_high.tsv","../synthesis/data")
wide <- dcast(reference,mark~side,value.var="effect")
setnames(wide,"mark","measurement")
checks$high <- check_columns(local[measurement %in% wide$measurement],wide,
                             "high and low local effects","measurement",tolerance=1e-10)
pieces <- read("scale_fifths_terms.tsv",old)[local=="ac20" & gene_rank=="ac20" & fifth==5 & mass=="equal"]
checks$terms <- check_columns(local[measurement %in% c("amount","composition")],
   data.table(measurement=c("amount","composition"),gap=c(pieces$amount,pieces$composition)),
   "amount and composition","measurement",tolerance=1e-10)

# A two-dimensional stratum must contain genes from both groups.
cells <- read("matching_cells.tsv.gz")
exposures <- archive("scale_exposures")
independent <- list()
for (ranking_name in c("ac20","P21ratio")) for (local_name in c("ac20","P21ratio")) {
  ids <- groups[get(paste0(ranking_name,"_q"))==5,gene]
  y <- exposures[local==local_name,.(gene_rank=ranking_name,local,gene,top=gene %in% ids,
     high_bin=floor(get(paste0("high_",local_name))/.1),
     low_bin=floor(get(paste0("low_",local_name))/.1))]
  y[,mass:=min(sum(top),sum(!top)),by=.(high_bin,low_bin)]
  y[,weight:=mass/.N,by=.(top,high_bin,low_bin)]
  independent[[length(independent)+1]] <- y
}
checks$weights <- check_columns(cells,rbindlist(independent),"common level and weights",
   c("gene","gene_rank","local"),tolerance=1e-14,exact=c("high_bin","low_bin","mass"))
balanced <- read("matched_changes.tsv")
prior <- read("scale_overlap.tsv",old)[width==.1 & comparator=="remaining" &
   mark=="H" & which=="top_minus_other" & gene_rank %in% c("ac20","P21ratio")]
checks$matched <- check_columns(balanced,prior,"extra widening under common support",c("gene_rank","local","match"),
  fields=names(balanced),tolerance=1e-9,exact=c("mass","top_n","other_n"))
write_comparisons(checks,"97g0104.tsv")
