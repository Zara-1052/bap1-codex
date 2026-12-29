# 97_gene_discussion/section_97g02_two_slopes.R
# Do high-minus-low 5hmCG gaps narrow between genes and widen within them?
# Slides 1 and 4, HTML 15–17. Unit is a DNA pool or a matched adult contrast.
# Inputs are 97g01 gene and pool means and the 38a sample order.
# Outputs under 97_gene_discussion/tables are fifth_levels.tsv, gaps.tsv,
# changes.tsv, slopes.tsv and adult_pool_gaps.tsv.
# Working directory is research/R
# Rscript 97_gene_discussion/section_97g02_two_slopes.R

suppressPackageStartupMessages(library(data.table))
source("38_gene_contacts/scale_models.R")
source("shared/precision.R")
setDTthreads(1L)
tables <- "97_gene_discussion/tables"
x <- fread(file.path(tables,"gene_pools.tsv.gz"))
samples <- fread("38_gene_contacts/tables/libraries.tsv")
stopifnot(identical(samples$offset,0:15),all(x$sample_id==samples$sample_id[x$offset+1L]))
key <- c("ranking","offset","sample_id","stage","sex","condition","batch")

# 1. The five local gaps are averages of each gene's own contrast.
# For the remaining genes average all four lower fifths together,
# keeping gene weights equal despite unequal fifth sizes.
pool_average <- function(rows) {
  rows[,.(genes=.N,overall=mean(overall),high=mean(high),low=mean(low),
           local_gap=mean(local_gap)),by=c(key,"fifth")]
}
fifths <- pool_average(x)
other <- pool_average(x[fifth<5][,fifth:= -1L])
all_groups <- rbind(fifths,other)
means <- all_groups[,.(genes=unique(genes),pools=.N,overall=mean(overall),
                        high=mean(high),low=mean(low),local_gap=mean(local_gap)),
                    keyby=.(ranking,fifth,stage,condition)]
print(means[ranking=="ac20" & fifth %in% c(1L,5L)])
write_precise(means,file.path(tables,"fifth_levels.tsv"))

# 2. For one adult control pool, compare the top and bottom groups over
# all their intervals. Then compare high and low positions in the top
# group alone. The latter comparison uses exactly the same top genes.
example <- fifths[ranking=="ac20" & offset==8]
print(example[order(fifth),.(fifth,genes,overall,high,low,local_gap)])
cat("Between-gene gap",example[fifth==5,overall]-example[fifth==1,overall],"\n")
cat("Within top genes",example[fifth==5,high-low],"\n")
between <- fifths[fifth %in% c(1L,5L),
    .(contrast="between",gap=overall[fifth==5]-overall[fifth==1]),by=key]
within <- all_groups[,.(contrast=ifelse(fifth== -1,"other",paste0("fifth",fifth)),gap=local_gap),by=key]
gaps <- rbind(between,within)
setorder(gaps,ranking,contrast,offset)
stopifnot(all(gaps[, .N,by=.(ranking,contrast)]$N==16L))
write_precise(gaps,file.path(tables,"gaps.tsv"))
averages <- gaps[,.(control=mean(gap[condition=="control"]),mutant=mean(gap[condition=="mutant"])),
                by=.(ranking,contrast,stage)]
averages[,change:=mutant-control]
print(averages[ranking=="ac20" & contrast %in% c("between","fifth5","other")])
write_precise(averages,file.path(tables,"slopes.tsv"))

# 3. Pair adults by sex and batch. The same four differences give the
# interval on a group mean. P12 suffixes identify different pools. The
# early comparison adjusts for sex and leaves pools unpaired.
adult <- dcast(gaps[stage=="adult"],ranking+contrast+sex+batch~condition,value.var="gap")
adult[,difference:=mutant-control]
print(adult[ranking=="ac20" & contrast=="fifth5"])
write_precise(adult,file.path(tables,"adult_pool_gaps.tsv"))
effects <- gaps[,{
  if (!identical(offset,0:15)) stop("Unexpected order at ",.BY$contrast)
  fit <- pool_contrasts(gap)
  fit[,.(stage,estimate,df,lo=estimate-radius,hi=estimate+radius)]
},by=.(ranking,contrast)]
print(effects[contrast %in% c("fifth5","other")])
write_precise(effects,file.path(tables,"changes.tsv"))
cat("Saved all pool measurements and the two-scale contrasts in",tables,"\n")
