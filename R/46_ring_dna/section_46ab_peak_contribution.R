# 46_ring_dna/section_46ab_peak_contribution.R
# How much of the large DNA decrease occurs at sites where both marks rise?
# Unit: H2AK119ub gain summit compared with every other gain in its test panel.
# Inputs: 46k summit measurements, 03a peaks, historical 07c/08b
# full-width calls and 09a corrected counts and calls.
# Outputs: 46_ring_dna/tables/{contribution,full_comparison,
# endpoint_changes}.tsv, historical/{contribution,full_comparison}.tsv
# Working directory: research/R
# Rscript 46_ring_dna/section_46ab_peak_contribution.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("45_acquisition/genomic_intervals.R")
tables <- "46_ring_dna/tables"
historical <- "46_ring_dna/historical"
dir.create(historical,showWarnings=FALSE)
read_input <- function(file) data.table::fread(file,data.table=FALSE,na.strings="NA")
sites <- readRDS(file.path(tables,"properties.rds"))
ub <- read_input("03_regions/tables/ub.tsv.gz")
archive <- read_input("07_regional_counts/historical/adult_peaks_records.tsv.gz")
fits <- read_input("08_pool_models/historical/peaks_sex_batch_models.tsv.gz")
fixed <- read_input("09_endpoint_effects/tables/adult_peaks_effects.tsv.gz")
data.table::setDTthreads(1L)
outcomes <- c(mc="mc",hmc="hmc",total="modc")

# 1. Recover the original test key without altering any interval.
# Chapter 07 stored the raw numeric DiffBind start in the historical
# table. Keep the source row and restore the omitted base only in 09a.
ub$row <- seq_len(nrow(ub))-1L
full <- ub %>% transmute(chrom,start=start+1L,end,row,center,direction) %>%
  inner_join(select(archive,source_idx,chrom,start,end,Annotation),
             by=c("chrom","start","end"),relationship="one-to-one")
stopifnot(nrow(full)==nrow(archive),!anyDuplicated(full$source_idx))
summits <- filter(sites,panel=="ub",direction=="gain")
shared <- inner_join(summits,select(full,source_idx,chrom,row,center,direction),
                     by=c("chrom","row","center","direction"),relationship="one-to-one")
unmatched <- anti_join(summits,full,by=c("chrom","row","center","direction"))
print(unmatched[c("row","chrom","center","ring_direction")])
data.table::fwrite(unmatched[c("row","chrom","center","ring_direction")],
                   file.path(tables,"contribution_unmatched.tsv"),sep="\t")

# 2. An unestimable constant region has zero change and q=1. Direction
# for a significant full-width result comes from the fitted log odds.
for (mark in names(outcomes)) {
  field <- outcomes[[mark]]
  old <- filter(fits,method=="edgeR",mark==field)
  corrected <- fixed[fixed$mark==field, ]
  i <- match(shared$source_idx,old$source_idx)
  j <- match(shared$source_idx,corrected$source_idx)
  stopifnot(!anyDuplicated(old$source_idx),!anyNA(i),!anyNA(j),all(is.finite(old$q[i])),
            all(corrected$zero_based_start[j]==ub$start[shared$row+1L]),
            all(corrected$exclusive_end[j]==ub$end[shared$row+1L]))
  constant <- i[is.na(old$beta[i])]
  stopifnot(all(old$q[constant]==1 & old$delta[constant]==0))
  original_call <- ifelse(old$q[i]<.05,sign(old$beta[i]),0L)
  stopifnot(all(original_call==corrected$original_call[j]),all(corrected$archived[j]))
  shared[[paste0("archive_",mark)]] <- old$delta[i]
  shared[[paste0("archive_",mark,"_call")]] <- original_call
  shared[[paste0("corrected_",mark)]] <- corrected$effect[j]
  shared[[paste0("corrected_",mark,"_call")]] <- corrected$call[j]
  cat(mark,"changed calls among shared gain summits",sum(original_call!=corrected$call[j]),"\n")
}
saveRDS(shared,file.path(tables,"contribution_sites.rds"))

# 3. For every comparison, the reference is all sites outside that
# subset, including sites without a RING1B test. Form genomic intervals
# on differences, on log risk ratios and on the fraction of all events.
interval <- function(z,log_scale=FALSE) {
  y <- if (log_scale) log(z) else z
  width <- qt(.975,18)*sqrt(18/19*sum((y[-1]-mean(y[-1]))^2))
  out <- y[1]+c(0,-width,width)
  if (log_scale) exp(out) else out
}
event_rate <- function(chr,member,event) {
  count <- function(mask) {
    n <- tabulate(match(chr[mask],autosomes),nbins=19)
    c(sum(n),sum(n)-n)
  }
  n <- count(member)
  m <- count(!member)
  a <- count(member & event)
  b <- count(!member & event)
  stopifnot(min(n,m)>0)
  p <- a/n
  q <- b/m
  gap <- interval(p-q)
  ratio <- if (min(a,b)>0) interval(p/q,TRUE) else
    c(if (q[1]>0) p[1]/q[1] else NA_real_,NA_real_,NA_real_)
  share <- if (min(a+b)>0) interval(a/(a+b)) else rep(NA_real_,3)
  data.frame(n=n[1],events=a[1],ref_n=m[1],ref_events=b[1],rate=p[1],ref_rate=q[1],
    rate_difference=gap[1],lo=gap[2],hi=gap[3],ratio=ratio[1],rr_lo=ratio[2],rr_hi=ratio[3],
    share=share[1],share_lo=share[2],share_hi=share[3])
}

# 4. Keep the three denominators distinct. Two five-point rules ask
# about reproducibility in both batches or agreement across geometries.
summarize_version <- function(version) {
  means <- rates <- list()
  for (panel in c("core","full","both")) {
    z <- if (panel=="core") summits else shared
    sets <- with(z,list(joint_gain=ring_direction=="gain",joint_no_ac=ring_direction=="gain" & !ctrl_ac,
       joint_ac=ring_direction=="gain" & ctrl_ac,joint_loss=ring_direction=="loss",all_no_ac=!ctrl_ac))
    for (group in names(sets)) for (mark in names(outcomes)) {
      subset <- sets[[group]]
      base <- paste0("core_adult_",mark)
      core <- z[[paste0(base,"_all_d")]]
      first <- z[[paste0(base,"_B1_d")]]
      second <- z[[paste0(base,"_B2_d")]]
      field <- paste(version,mark,sep="_")
      value <- if (panel=="core") core else z[[field]]
      call <- z[[paste0(field,"_call")]]
      header <- data.frame(panel,group,mark)
      if (panel!="both") for (label in c("subset","remainder")) {
        v <- value[if (label=="subset") subset else !subset]
        means[[length(means)+1L]] <- data.frame(header,which=label,n=length(v),mean=mean(v),median=median(v),
          q10=quantile(v,.1,names=FALSE),q90=quantile(v,.9,names=FALSE))
      }
      for (direction in c("positive","negative")) {
        sign <- if (direction=="positive") 1 else -1
        twice <- first*sign>5 & second*sign>5
        tests <- list(point=value*sign>1e-6,five=value*sign>5)
        if (panel=="core") tests$both_batches_five <- twice
        if (panel=="full") tests$edgeR <- call*sign>0
        if (panel=="both") tests <- list(both_batches_five_and_full_edgeR=twice & call*sign>0,
                                          both_five=core*sign>5 & value*sign>5)
        for (rule in names(tests))
          rates[[length(rates)+1L]] <- data.frame(header,direction,rule,event_rate(z$chrom,subset,tests[[rule]]))
      }
    }
  }
  list(rates=bind_rows(rates),means=bind_rows(means))
}
old <- summarize_version("archive")
current <- summarize_version("corrected")
write_precise(old$rates,file.path(historical,"contribution.tsv"))
write_precise(old$means,file.path(historical,"full_comparison.tsv"))
write_precise(current$rates,file.path(tables,"contribution.tsv"))
write_precise(current$means,file.path(tables,"full_comparison.tsv"))
changes <- inner_join(old$rates,current$rates,by=c("panel","group","mark","direction","rule"),
                       suffix=c("_old","_new"),relationship="one-to-one") %>%
  mutate(change=events_new-events_old,ref_change=ref_events_new-ref_events_old)
write_precise(changes,file.path(tables,"endpoint_changes.tsv"))
print(filter(changes,group=="joint_gain",mark=="total",direction=="negative") %>%
  select(panel,rule,n_new,events_old,events_new,ref_events_old,ref_events_new,ratio_new,share_new))
cat("Historical and corrected contribution estimates saved separately\n")
