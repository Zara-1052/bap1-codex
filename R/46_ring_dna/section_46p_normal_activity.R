# 46_ring_dna/section_46p_normal_activity.R
# Is the activity gap also visible when normal studies define the high group?
# Unit: a summit in four activity and RING1B groups with one mean per pool.
# Inputs: 47b/c public track measurements and 46h/k lab measurements.
# Outputs: 46_ring_dna/tables/normal_{features.tsv.gz,overlap.tsv,effects.tsv.gz}
# and normal_members.rds.
# Working directory: research/R
# Rscript 46_ring_dna/section_46p_normal_activity.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("shared/age_effects.R")
source("46_ring_dna/quartet_contrasts.R")
tables <- "46_ring_dna/tables"
references <- "47_progression/tables"
data.table::setDTthreads(2L)
read_signal <- function(name) data.table::fread(file.path(references,paste0(name,".tsv.gz")),
                                                 na.strings="NA",data.table=FALSE)
sites <- readRDS(file.path(tables,"properties.rds"))
lab <- readRDS(file.path(tables,"joint.rds"))$lab
pools <- dna_pools()
measures <- c("P20","P21","P7","P10","P14","P22_Brd4","Laas","Zhao","P12","adult","P21_input")

# 1. Panel and source row identify the summit in chapter 47. Check the
# entire 1,001 bp interval, including both ends, before combining tracks.
source <- read_signal("reference_signal")
second <- read_signal("independent_measurements")
key <- c("id","panel","chrom","start","end")
ref <- left_join(filter(source,panel %in% c("ring","ub")),second,by=key,relationship="one-to-one")
id <- paste(sites$panel,ifelse(sites$panel=="ring",sites$ring_source_row,sites$ub_source_row),sep="_")
at <- match(id,ref$id)
stopifnot(!anyDuplicated(ref$id),!anyNA(at),all(ref$chrom[at]==sites$chrom),
          all(ref$start[at]==sites$center-500),all(ref$end[at]==sites$center+501))
v <- ref[at,c("d4","d8","d14","wt_brd","P21_IP","P21_input","P7_IP","P7_input")]
print(colSums(is.na(v)))

# 2. Laas uses a log2 IP/input ratio. Zhao compares two deposited
# normalized tracks after a 0.05 offset. Keep both control ages and changes.
normal <- v %>% mutate(P7=log2((P7_IP+.01)/(P7_input+.01)),
    P21=log2((P21_IP+.01)/(P21_input+.01)),P20=log2(d14+.05),P10=log2(d4+.05),P14=log2(d8+.05),
    Laas=P21-P7,Zhao=P20-P10,P22_Brd4=log2(wt_brd+.05),
    P12=sites$near_P12_ac_c,adult=sites$near_adult_ac_c)
features <- bind_cols(sites[c("chrom","center","row","panel")],normal)
write_precise(features,file.path(tables,"normal_features.tsv.gz"),digits=10)

# 3. In each group use the top fifth, or fix the threshold at the
# 80th percentile of dual gains in both groups. Exclude values on the
# boundary from the high set. The denominator can change with missingness.
membership <- profiles <- summaries <- list()
for (panel in c("ring","ub")) {
  base <- sites$panel==panel & sites$ub_direction=="gain"
  for (name in measures) {
    value <- normal[[name]]
    a <- base & sites$ring_direction=="gain" & is.finite(value)
    b <- base & sites$ring_direction=="other" & is.finite(value)
    cutoff <- unname(quantile(value[a],.8))
    for (rule in c("fixed","own")) {
      other <- if (rule=="fixed") cutoff else unname(quantile(value[b],.8))
      high <- (a & value>cutoff) | (b & value>other)
      g <- list(which(a & high),which(a & !high),which(b & high),which(b & !high))
      stopifnot(min(lengths(g))>5L,!anyDuplicated(unlist(g)))
      header <- data.frame(panel,reference=name,rule,both_cut=cutoff,other_cut=other,
                     setNames(as.list(lengths(g)),paste0("n",1:4)))
      tag <- paste(panel,name,rule)
      membership[[tag]] <- g
      profiles[[tag]] <- bind_rows(lapply(1:4,function(j) {
        x <- sites[g[[j]], ]
        data.frame(header,category=c("gain_hi","gain_lo","ref_hi","ref_lo")[j],
          active=sum(x$ctrl_ac),ac_loss=sum(x$ac_direction=="loss"),young_active=sum(x$young_ac),
          ac_ctrl=mean(x$near_adult_ac_c),ac_delta=mean(x$near_adult_ac_d),
          ub=mean(x$near_adult_ub_d),ring=mean(x$near_adult_ring_d),me3=mean(x$near_adult_me3_d),
          raw_earlier=mean(x$q30_near_earlier_batch_d))
      }))
      for (zone in c("core","flank")) {
        result <- quartet_effects(lab[,zone, ],g,"mean",sites$chrom,pools)
        result$header <- data.frame(header,region=zone,result$header,row.names=NULL)
        summaries[[length(summaries)+1L]] <- result
      }
    }
  }
}
effects <- fit_quartets(summaries,pools)
print(filter(effects,panel=="ub",rule=="own",mark=="total",region=="core",group=="difference") %>%
        select(reference,n1,n2,n3,n4,adult,adult_lo,adult_hi))
saveRDS(membership,file.path(tables,"normal_members.rds"))
write_precise(bind_rows(profiles),file.path(tables,"normal_overlap.tsv"))
write_precise(effects,file.path(tables,"normal_effects.tsv.gz"))
cat("Saved independent activity definitions, overlaps and effects in",tables,"\n")
