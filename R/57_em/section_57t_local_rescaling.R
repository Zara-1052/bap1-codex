# 57_em/section_57t_local_rescaling.R
# Is the strand gap rescaled by the same factor as the contrast between neighboring sites?
# Unit: consecutive sampled CpGs in a 500 bp window. Each endpoint can contribute.
# Inputs: 57a, 57f and the original local comparison reproduced in 57x02.
# Outputs: 57_em/tables/rescaling{,_screens}.tsv.gz, local_endpoints.rds and local_products.rds.
# Working directory: research/R
# Rscript 57_em/section_57t_local_rescaling.R

suppressPackageStartupMessages(library(dplyr))
source("57_em/local_changes.R")
data <- em_panel()
panel <- data$panel
registry <- readRDS(file.path(em_tables,"reference_P39.rds"))
external <- outside_profiles(registry)
chrom <- registry$chrom
window <- count_windows(panel)
covered <- data$min_depth>=3L
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
stopifnot(all(panel$pos0==registry$pos),all(match(panel$chrom,autosomes)==chrom))

# 1. In M1, orient the sampled pair using the two seven-week mice.
# Choose adjacency before applying any depth cutoff. This prevents
# unmeasured sites from changing which other sites are neighbors.
initial <- window_neighbors(panel,screen_sites(panel,"12")$gain)
available <- subset(initial,covered[left] & covered[right])
example <- choose_endpoints(available,external$seven_weeks,2,499,"strand_mean")
print(head(data.frame(panel[example$anchor,1:3],neighbor=panel$pos0[example$partner],
                      example[c("end","side","between_sign")])))
cat(nrow(initial),"consecutive pairs,",nrow(available),"with EM support,",nrow(example),"directions\n")

# 2. Apply every orientation to the same measured control and mutant.
# The other sex from this batch, an external age or nanopore can each
# choose a direction. Each comparison has its own measured support.
test_assignment <- function(id) {
  a <- assignments[id,]
  held <- data$percent[,a$opp,]
  other <- data$percent[,a$opp+4,]
  choose <- c(list(extra_ctrl=held,extra_mut=other,extra_both=(held+other)/2),external)
  pair <- data$percent[,c(a$j,a$j+4L),]
  gap <- pair[,,1]-pair[,,2]
  level <- (pair[,,1]+pair[,,2])/2
  sets <- screen_sites(panel,a$screen)
  endpoints <- stats <- records <- list()
  for (group in local_regions) {
    candidates <- window_neighbors(panel,sets[[group]])
    pairs <- subset(candidates,covered[left] & covered[right])
    cuts <- if (group=="gain") 1:4 else 1L
    for (source in names(choose)) for (cut in cuts) {
      low <- local_ranges[cut,1]
      high <- local_ranges[cut,2]
      for (endpoint in c("strand_mean","strand_strand")) {
        selected <- choose_endpoints(pairs,choose[[source]],low,high,endpoint)
        values <- endpoint_products(selected,endpoint,gap,level,chrom)
        key <- paste(group,source,endpoint,low,high)
        records[[key]] <- data.frame(group,source,endpoint,low,high,pair=a$pair,screen=as.integer(a$screen),
           directions=nrow(selected),distinct_pairs=length(unique(selected$left)),
           windows=length(unique(window[selected$left])),t(values[1,]),row.names=NULL)
        endpoints[[key]] <- as.matrix(selected[c("left","right","end")])
        stats[[key]] <- values
      }
    }
  }
  cat(id,length(stats),"tests\n")
  list(rows=bind_rows(records),endpoints=endpoints,stats=stats)
}
fits <- parallel::mclapply(rownames(assignments),test_assignment,mc.cores=workers)
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) stop(fits[[bad[1]]])
names(fits) <- rownames(assignments)
records <- bind_rows(lapply(fits,"[[","rows"))
products <- lapply(fits,"[[","stats")
saveRDS(products,file.path(em_tables,"local_products.rds"))
saveRDS(lapply(fits,"[[","endpoints"),file.path(em_tables,"local_endpoints.rds"))

# 3. A common affine change predicts equality of the two cross-products.
# Divide within each assignment only when every denominator stays positive.
# Averages over the two early screens give one observation per adult pair.
ratios <- list(ratio_products=c("Mc_times_Cn","Cc_times_Mn"),ratio_gap=c("gap_M","gap_C"),
               ratio_neighbor=c("neighbor_M","neighbor_C"))
summary <- bind_rows(lapply(names(products[[1]]),function(key) {
  h <- strsplit(key," ",fixed=TRUE)[[1]]
  z <- lapply(products,"[[",key)
  for (name in names(ratios)) {
    columns <- ratios[[name]]
    if (!all(vapply(z,function(v) min(v[,columns[2]])>0,TRUE))) next
    z <- lapply(z,function(v) {
      added <- v[,columns[1]]/v[,columns[2]]
      v <- cbind(v,added)
      colnames(v)[ncol(v)] <- name
      v
    })
  }
  pooled <- paired_intervals(z,assignments$pair)
  data.frame(group=h[1],source=h[2],endpoint=h[3],low=as.integer(h[4]),high=as.integer(h[5]),
           metric=pooled$metric,value=pooled$value,lo=pooled$chr_lo,hi=pooled$chr_hi,pooled[pair_labels])
}))
print(subset(summary,group=="gain" & low==2 & high==499 & metric=="ratio_products",
     select=c(source,endpoint,value,lo,hi)))

# 4. Match the other-sex control test to the directed-pair calculation
# from the independent review. Here the two orders are interleaved.
earlier <- read.delim("57_alternatives/tables/local_screens.tsv.gz")
left <- filter(earlier,minimum==3,orientation=="other_sex",separation=="all")
right <- filter(records,source=="extra_ctrl",endpoint=="strand_mean",low==2,high==499,
                group %in% c("gain","loss"))
join <- inner_join(left,right,by=c("group","screen","pair"),relationship="one-to-one")
stopifnot(nrow(join)==16,all(join$directions.x==join$directions.y),
          all(join$distinct_pairs.x==join$distinct_pairs.y),max(abs(join$residual.x-join$residual.y))<1e-8)
write_precise(records,file.path(em_tables,"rescaling_screens.tsv.gz"))
write_precise(summary,file.path(em_tables,"rescaling.tsv.gz"))
cat(nrow(summary),"local estimates saved in",em_tables,"\n")
