# 25_assays/section_25j_hox.R
# Is the Hox share shift robust to boundaries, pairing and an earlier counting error?
# Unit: a cluster set within a numbered or reassigned pair and a date.
# Inputs: 25a Hox territories and 25d full and positive-TLEN-only counts.
# Outputs: tables/hox/ pairs, collection-level effects, all re-pairings,
# the historical half-count results and their changes after restoring mates.
# Working directory: research/R
# Rscript 25_assays/section_25j_hox.R

library(data.table)
setDTthreads(1L)
source("25_assays/excess_share.R")
source("shared/precision.R")
root <- "25_assays/tables"
out <- file.path(root,"hox")
dir.create(out,showWarnings=FALSE)
territory <- fread(file.path(root,"territory.tsv"),integer64="double")[chrom=="autosomes"]
counts <- readRDS(file.path(root,"all_counts.rds"))[assay_sample==TRUE]
assays <- c(H2AK119ub_P12="P12_ub",H2AK119ub_adult_reference="adult_ub",
            H3K27me3_P12="P12_me3",H3K27me3_adult="adult_me3",RING1B_adult="RING1B")
counts[,assay:=unname(assays[assay])]
counts[,sample:=name]
counts[,quiet:=quiet_genic+quiet_inter]
areas <- c(hoxspan=territory$hox_span_bins,hoxgene=territory$hox_gene_bins,
           n_hox=territory$hox_span_bins,quiet=territory$quiet_genic+territory$quiet_inter)/territory$readable_bins
print(areas)

# 25j.1  Compute the same ratio using a span and a union of gene intervals ----
# The earlier assay summary used exact endpoints for fragments but
# binned intervals for territory. Keep that combination as n_hox.
# hoxspan and hoxgene assign both by 50 bp bins.
hox_comparison <- function(ctrl,mut,region) {
  sc <- ctrl[[region]]/ctrl$readable_total
  sm <- mut[[region]]/mut$readable_total
  qc <- ctrl$quiet/ctrl$readable_total
  qm <- mut$quiet/mut$readable_total
  hox <- excess_ratio(sc,sm,areas[region])
  quiet <- excess_ratio(qc,qm,areas["quiet"])
  data.table(raw_hox=log2(sm/sc),raw_quiet=log2(qm/qc),
    R_hox=hox,R_quiet=quiet,adj=positive_log_ratio(hox,quiet),hox_enrich_ctrl=sc/areas[region],
    hox_enrich_mut=sm/areas[region],hox_count_ctrl=ctrl[[region]],hox_count_mut=mut[[region]])
}
two <- counts[version=="full" & pair=="260810_p1"]
print(hox_comparison(two[genotype=="ctrl"],two[genotype=="mut"],"hoxspan"))

# 25j.2  Retain each dated pair and each release ----
# For historical measurements the public adult fragments remain identical.
# Only lab BAMs pass through the historical TLEN gate.
older <- counts[(input=="lab_bam" & version=="historical") | (input!="lab_bam" & version=="full")]
now <- counts[version=="full"]
choices <- list(current=now,historical=older)
paired <- dates <- reassign <- list()
for (release in names(choices)) {
  d <- choices[[release]][order(number)]
  for (region_name in c("hoxspan","hoxgene","n_hox")) {
    z <- d[,{
      control <- .SD[genotype=="ctrl"]
      mutant <- .SD[genotype=="mut"]
      stopifnot(nrow(control)==1L,nrow(mutant)==1L)
      cbind(ctrl=control$name,mut=mutant$name,hox_comparison(control,mutant,region_name))
    },by=.(assay,date,pair,primary,number)]
    paired[[paste(release,region_name)]] <- cbind(release=release,region=region_name,z)
  }
  # For dates average log shares first, then subtract the expected area.
  # Pairings are not required for this quantity.
  date_effect <- d[,{
    geometric <- function(x,g) exp(mean(log(x[genotype==g])))
    sc <- geometric(hoxspan/readable_total,"ctrl")
    sm <- geometric(hoxspan/readable_total,"mut")
    qc <- geometric(quiet/readable_total,"ctrl")
    qm <- geometric(quiet/readable_total,"mut")
    Rh <- excess_ratio(sc,sm,areas["hoxspan"])
    Rq <- excess_ratio(qc,qm,areas["quiet"])
    list(n_ctrl=sum(genotype=="ctrl"),n_mut=sum(genotype=="mut"),raw_hox=log2(sm/sc),adj=positive_log_ratio(Rh,Rq))
  },by=.(assay,date,primary)]
  dates[[release]] <- date_effect

  # 25j.3  Exchange mutants only among controls collected on the same date ----
  # A one-permutation date stays fixed. Keep 260430 last to reproduce
  # the original mixed-date labeling. Also evaluate 260810 on its own.
  for (assay_name in names(split(d,d$assay))) {
    group <- d[assay==assay_name]
    ring <- assay_name=="RING1B"
    order_dates <- if (ring) c("260810","260430") else sort(unique(group$date))
    matchings <- within_date_pairs(group,order_dates)
    for (j in seq_along(matchings)) {
      m <- matchings[[j]]
      c <- group[match(m$ctrl,name)]
      u <- group[match(m$mut,name)]
      test <- hox_comparison(c,u,"hoxspan")
      label <- if (ring)
        paste(sub("RING1B_[0-9]+_([0-9]+)_.*","\\1",c$name),
              sub("RING1B_[0-9]+_([0-9]+)_.*","\\1",u$name),sep="/") else
        paste(sub(".*Ctrl","Ctrl",c$name),sub(".*Mut","Mut",u$name),sep="/")
      for (subset in if (ring) c("all","primary") else "all") {
        included <- if (subset=="all") rep(TRUE,nrow(c)) else c$primary
        z <- test$adj[included]
        reassign[[paste(release,assay_name,j,subset)]] <- data.table(
             release,assay=assay_name,cohort=subset,pairing=paste(label[included],collapse="; "),
             adj_mean=mean(z),adj_negative=sum(z<0),n=length(z))
      }
    }
  }
}
pairs <- rbindlist(paired)
means <- pairs[,.(n_pairs=.N,adj_mean=mean(adj),adj_negative=sum(adj<0),
          raw_hox_mean=mean(raw_hox),raw_hox_negative=sum(raw_hox<0),
          R_quiet_mean=mean(R_quiet)),by=.(release,region,assay)]
print(means[region=="hoxspan"])
print(pairs[region=="hoxspan" & release=="current" & primary==TRUE,
            .(n=.N,raw=mean(raw_hox),adj=mean(adj),negative=sum(adj<0)),by=assay])
change <- dcast(pairs,assay+date+pair+region+primary~release,value.var=c("raw_hox","adj"))
change[,c("raw_change","adjusted_change"):=list(raw_hox_current-raw_hox_historical,adj_current-adj_historical)]
write_precise(pairs,file.path(out,"hox_pairs.tsv"))
write_precise(means,file.path(out,"hox_summary.tsv"))
write_precise(rbindlist(dates,idcol="release"),file.path(out,"hox_dates.tsv"))
write_precise(rbindlist(reassign),file.path(out,"hox_repairings.tsv"))
write_precise(change,file.path(out,"hox_correction.tsv"))
cat("Saved Hox comparisons under three boundary rules in",out,"\n")
