# 85_region_review/section_85r06_genomic_scale.R
# Does a megabase association persist inside the same neighborhoods?
# Unit: a valid 25 kb bin, that bin centered on its neighborhood, or one Mb.
# Inputs: 26c date maps, 80f–k regional measures and predictor pairs,
#         39g2 contact annotation and 85r01 linked DNA measurements.
# Outputs: 85_region_review/tables/{correlations,activity_fifths,hub_means}.tsv,
#          map_members.tsv.gz, map_means.tsv and hub_members.tsv
# Working directory: research/R
# Rscript 85_region_review/section_85r06_genomic_scale.R

suppressPackageStartupMessages(library(dplyr))
source("85_region_review/regional_measurements.R")
source("shared/decimal_input.R")
data.table::setDTthreads(1L)
x <- review_design()
quiet <- tsv_decimal("26_background/tables/maps/regional_maps_1mb_by_date.tsv.gz")
hubs <- as.data.frame(readRDS("39_contact_reviews/tables/grid.rds"))
pairs <- read.delim(file.path(discord_tables,"map_rho.tsv"))
fields <- c("adult_T","adult_share","adult_M","adult_H","all_CAC_diff","adult_gst_response",
            "adult_k36me2_baseline","cov_change","adult_ub_raw","adult_ub_response","adult_ac_raw",
            "P12_ub_raw","P13_change","adult_change","emseq_CAC","wgbs_CAC","all_CC_diff","all_other_CA_diff")

# 1. Recover the mean H2AK119ub log ratio across four collection dates.
# Exclude the whole megabase where it intersects the Cre-sensitive
# region or the other broad exclusion. Keep ≥200 kb quiet DNA per Mb.
date_map <- quiet %>% filter(mark=="H2AK119ubLate",quiet_bp>=200000) %>% arrange(chrom,mb,date,.locale="C")
stopifnot(!anyDuplicated(date_map[c("chrom","mb","date")]),all(is.finite(date_map$lr)))
map <- date_map %>% group_by(chrom,mb) %>% summarise(dates=n(),ub_check=mean(lr),.groups="drop")
stopifnot(all(map$dates==4L))
joined <- x %>% mutate(mb=start%/%1000000L) %>%
   left_join(map,by=c("chrom","mb"),relationship="many-to-one") %>%
   mutate(available=!(chrom=="chr6" & mb==64) & !(chrom=="chr8" & mb>=30 & mb<=71) & is.finite(ub_check)) %>%
   group_by(chrom,mb) %>% mutate(bins=n(),use=available & bins>=20L) %>% ungroup()
stopifnot(all(joined$available==joined$map_ok))
print(table(joined$available,joined$use))
write_precise(select(joined,chrom,start,mb,ub_check,ub_map,available,bins,use),file.path(region_tables,"map_members.tsv.gz"))

# 2. Average finite values separately for each measurement. Compensate
# the running sum in input order to keep identical group means tied.
mean_of_bins <- function(v) {
  present <- v[is.finite(v)]
  if (!length(present)) return(NA_real_)
  total <- error <- 0
  for (value in present) {
    step <- value-error
    update <- total+step
    error <- (update-total)-step
    total <- update
  }
  total/length(present)
}
eligible <- filter(joined,use) %>% as.data.frame()
means <- eligible %>% group_by(chrom,mb) %>% summarise(across(all_of(c(fields,"ub_map")),mean_of_bins),
                 .groups="drop") %>% as.data.frame()
j <- match(paste(eligible$chrom,eligible$mb),paste(means$chrom,means$mb))
stopifnot(!anyNA(j))
within <- eligible[fields]-means[j,fields]
print(head(data.frame(eligible[c("chrom","start","adult_T")],parent=means$adult_T[j],deviation=within$adult_T)))
write_precise(means,file.path(region_tables,"map_means.tsv"))

# 3. Compare only the ordered pairs examined in 80k. Use its keys
# to identify the pairs, reranking after dropping missing observations.
unit_correlations <- function(data,label) {
  keys <- filter(pairs,unit==label,predictor %in% c(fields,"ub_map"),outcome %in% c(fields,"ub_map"))
  bind_rows(lapply(seq_len(nrow(keys)),function(k) {
    a <- data[[keys$predictor[k]]]
    b <- data[[keys$outcome[k]]]
    ok <- is.finite(a) & is.finite(b)
    data.frame(keys[k,c("unit","predictor","outcome")],n=sum(ok),
               rho=cor(a[ok],b[ok],method="spearman"),reference=keys$rho[k])
  }))
}
result <- bind_rows(unit_correlations(x,"25kb"),unit_correlations(within,"within_1Mb"),
                    unit_correlations(means,"1Mb"))
print(filter(result,predictor %in% c("ub_map","adult_ub_raw"),outcome %in% c("adult_T","adult_share")))
write_precise(result,file.path(region_tables,"correlations.tsv"))

# 4. Give every megabase one vote. Because the map has no ties and
# its length is divisible by five, exactly one fifth enters each group.
stopifnot(!anyDuplicated(means$ub_map),nrow(means)%%5L==0L)
ranked <- means %>% arrange(ub_map) %>% mutate(fifth=1L+(row_number()-1L)%/%(n()/5L))
summary <- bind_rows(lapply(fields,function(k) {
  ranked %>% filter(is.finite(.data[[k]])) %>% group_by(fifth) %>%
    summarise(field=k,n_units=n(),avg=mean(.data[[k]]),negative=sum(.data[[k]]<0),
              positive=sum(.data[[k]]>0),.groups="drop")
}))
print(filter(summary,field=="adult_T"))
write_precise(summary,file.path(region_tables,"activity_fifths.tsv"))

# 5. How many strong contact bins can contribute to these measurements?
# Their fixed genomic uncertainty uses all 19 leave-one-autosome means.
strong <- hubs %>% filter(valid,hub) %>% select(all_of(regional_keys))
h <- inner_join(strong,x,by=regional_keys,relationship="one-to-one")
print(anti_join(strong,x,by=regional_keys))
outcomes <- c("adult_T","adult_share","adult_M","adult_H","all_CAC_diff")
hub_mean <- function(k) {
  v <- h[[k]]
  omit <- vapply(autosomes,function(chr) mean(v[h$chrom!=chr]),0)
  half <- 2.100922*sqrt(18*mean((omit-mean(omit))^2))
  data.frame(field=k,n=nrow(h),mean=mean(v),genome_lo=mean(v)-half,genome_hi=mean(v)+half,positive=sum(v>0))
}
estimates <- bind_rows(lapply(outcomes,hub_mean))
print(estimates)
write_precise(estimates,file.path(region_tables,"hub_means.tsv"))
write_precise(select(h,all_of(c(regional_keys,outcomes))),file.path(region_tables,"hub_members.tsv"))
cat(nrow(strong),"strong bins,",nrow(h),"retained,",nrow(means),"megabases saved in",region_tables,"\n")
