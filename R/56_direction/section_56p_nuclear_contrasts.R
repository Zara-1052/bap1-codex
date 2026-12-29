# 56_direction/section_56p_nuclear_contrasts.R
# How strongly does pooling nuclei affect the estimated gap?
# Unit: one normal reference class or preparation on the gain and loss sets.
# Inputs: 56o per-chromosome sums for matched strands within or across nuclei.
# Outputs: 56_direction/tables/atlas_orientation{,_counts}.tsv.gz and atlas_scarce.tsv.
# Working directory: research/R
# Rscript 56_direction/section_56p_nuclear_contrasts.R

suppressPackageStartupMessages(library(dplyr))
source("56_direction/nuclear_pairs.R")
records <- data.table::fread(file.path(direction_tables,"atlas_strand_chrom.tsv.gz"),data.table=FALSE,nThread=1)
keys <- c("mode","source","category","class_name")
stopifnot(!anyDuplicated(records[c(keys,"screen","group","ch")]))
names(records)[names(records)=="count"] <- "n"
records$chrom <- autosomes[records$ch]
fields <- c("n",atlas_columns[-1])

# 1. In granule nuclei, compare support and signed gaps from the
# two pairing definitions. Restricting to one observation on each
# side adds a third test with a discrete response per nucleus.
example <- records %>% filter(category=="Granule",source=="all",class_name=="both",screen==11) %>%
  group_by(mode,group) %>% summarise(sites=sum(n),gap_pp=sum(gap)/sum(n),
                                    single_reads=sum(both_single)/sum(n),.groups="drop")
print(example)

# 2. Avoid ratios when any requested omission has no observations.
# Retain low positive counts, marking them for inspection. Matched
# gain-minus-loss effects keep the same screen for both populations.
one_source <- function(z) {
  info <- z[1,keys]
  values <- by_screen <- estimates <- list()
  smallest <- Inf
  for (arm in c("gain","loss")) {
    m <- screen_totals(z[z$group==arm,],fields)
    sizes <- vapply(m,function(x) x[,"n"],numeric(20L))
    smallest <- min(smallest,sizes)
    if (min(sizes)<=0) next
    normalized <- lapply(m,function(x) {
      d <- x[,-1]/x[,1]
      stopifnot(max(abs(d[,"hi"]-d[,"lo"]-d[,"gap"]))<1e-8,max(abs(rowSums(d[,1:3])-1))<1e-8)
      d
    })
    values[[arm]] <- normalized
    whole <- do.call(rbind,lapply(m,function(x) x[1,1:4]))
    colnames(whole)[1] <- "count"
    means <- do.call(rbind,lapply(normalized,function(x) x[1,-(1:3)]))
    by_screen[[arm]] <- data.frame(info[rep(1,4),],arm,screen=age_screens,whole,means,row.names=NULL)
    result <- screen_interval(normalized)
    estimates[[arm]] <- data.frame(info[rep(1,nrow(result)),],arm,quantity=result$measure,
       n_min=min(sizes[1,]),n_max=max(sizes[1,]),result[,-1],row.names=NULL)
  }
  if (smallest>0) {
    result <- screen_interval(Map("-",values$gain,values$loss))
    estimates$difference <- data.frame(info[rep(1,nrow(result)),],arm="gain_minus_loss",
             quantity=result$measure,result[,-1],row.names=NULL)
  }
  list(report=bind_rows(estimates),screens=bind_rows(by_screen),
       sparse=if (smallest<30) data.frame(info,minimum=smallest))
}
results <- lapply(split(records,do.call(paste,records[keys])),one_source)
estimates <- bind_rows(lapply(results,"[[","report"))
counts <- bind_rows(lapply(results,"[[","screens"))
scarce <- bind_rows(lapply(results,"[[","sparse"))
print(scarce)
print(estimates %>% filter(category=="Granule",quantity=="gap",class_name=="both",source=="all") %>%
           select(mode,arm,n_min,n_max,value,lo,hi))
write_precise(estimates,file.path(direction_tables,"atlas_orientation.tsv.gz"))
write_precise(counts,file.path(direction_tables,"atlas_orientation_counts.tsv.gz"))
write_precise(scarce,file.path(direction_tables,"atlas_scarce.tsv"))
cat(nrow(estimates),"contrasts and",nrow(scarce),"small sets saved in",direction_tables,"\n")
