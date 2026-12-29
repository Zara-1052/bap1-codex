# 25_assays/section_25f_share_changes.R
# Which mark and age combinations show more H2AK119ub-like redistribution?
# Unit: library, then a pair or all preparations collected on one date.
# Inputs: 25a territories and 25d full and read-1 midpoint counts.
# Outputs: tables/share/ per-library shares, enrichment and date or pair
# contrasts with duplicate, overlay numerator and RING1B date choices.
# Working directory: research/R
# Rscript 25_assays/section_25f_share_changes.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
out <- file.path(assay_root,"share")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
counts <- readRDS(file.path(assay_root,"all_counts.rds"))
cells <- fread(file.path(assay_root,"cells.tsv"))
core <- class_names[1:7]
calls <- paste0("ov_",overlay_names[2:4])
groups <- c(core,"quiet","outside_peaks","bound",calls)
contrasts <- c("me3_only","bivalent","active","ub_other","flank",calls,"quiet_inter","quiet_genic")
keep <- counts[assay_sample==TRUE & (version=="full" |
                      (version=="read1" & mark %in% c("ring1b","ub")))]
keep[,route:=ifelse(version=="full","pairs","samtools")]
keep[,sample:=library]
keep[,n_q30:=n_mapq30]
id <- c("assay","route","sample","genotype","date","pair")

# 25f.1  Start with the first RING1B control ----
# Measured shares use all seven readable classes in every denominator.
# A different question asks whether each share exceeds the fraction of
# genomic territory carrying that label. Compare the two quantities.
example <- keep[sample=="Ring1Bctrl1" & route=="pairs"]
print(example[,.(sample,date,readable_total,active,me3_only,ub_other)])
print(example[,.(active_fraction=active/readable_total,me3_fraction=me3_only/readable_total)])
sum_terr <- cells[class!="unreadable",sum(bins)]
base <- cells[class!="unreadable",.(fraction=sum(bins)/sum_terr),by=class]
territory <- setNames(base$fraction,base$class)
territory["quiet"] <- sum(territory[c("quiet_genic","quiet_inter")])
print(territory)

# 25f.2  Preserve the original all-bin overlay numerator ----
# The original overlay included some unreadable bins in both the observed
# numerator and the expected territory. Use only readable bins in both
# for the revised comparison. The seven primary classes are unchanged.
make_shares <- function(d,collapse,readable_overlay) {
  prefix <- if(collapse) "" else "dup_"
  denom <- if(collapse) d$readable_total else d$dup_readable
  x <- d[,c(id,"n_q30","n_unique"),with=FALSE]
  x[,dedup:=if(collapse) "unique" else "with_duplicates"]
  x[,readable_total:=denom]
  for (k in core) x[,(paste0("s_",k)):=d[[paste0(prefix,k)]]/denom]
  x[,s_quiet:=s_quiet_inter+s_quiet_genic]
  x[,s_outside_peaks:=s_quiet+s_flank]
  x[,s_bound:=s_ub_other+s_active+s_bivalent+s_me3_only]
  stopifnot(max(abs(x$s_bound+x$s_outside_peaks-1))<1e-14)
  for (k in calls) {
    count <- if (readable_overlay) sub("ov_","rd_",k) else k
    x[,(paste0("s_",k)):=d[[paste0(prefix,count)]]/denom]
  }
  x
}
share_rows <- enrich_rows <- territory_rows <- list()
for (definition in c("readable","historical")) {
  valid <- if(definition=="readable") cells[class!="unreadable"] else cells
  expected <- territory
  for (k in calls) expected[k] <- valid[overlay==sub("ov_","",k),sum(bins)]/sum_terr
  territory_rows[[definition]] <- data.table(group=names(expected),fraction=as.numeric(expected))
  s <- rbind(make_shares(keep,TRUE,definition=="readable"),
             make_shares(keep,FALSE,definition=="readable"))
  enrichment <- s[,c(id,"dedup"),with=FALSE]
  for (k in names(expected)) enrichment[,(paste0("e_",k)):=s[[paste0("s_",k)]]/expected[k]]
  share_rows[[definition]] <- s
  enrich_rows[[definition]] <- enrichment
}
shares <- rbindlist(share_rows,idcol="definition")
write_precise(shares,file.path(out,"library_shares.tsv"))
write_precise(rbindlist(territory_rows,idcol="definition"),file.path(out,"territory_shares.tsv"))
write_precise(rbindlist(enrich_rows,idcol="definition"),file.path(out,"library_enrichment.tsv"))

# 25f.3  Compare mean log shares, then subtract the quiet change ----
# Within a date each library receives equal weight. A numbered pair is
# another possible unit and can show heterogeneity hidden by that date.
# Preserve the two collections for the historical check and restrict
# RING1B to 260810 before interpreting its primary result.
date_compare <- function(x,unit_name) {
  x <- copy(x)
  x[,unit:=get(unit_name)]
  x[,unit_type:=unit_name]
  result <- x[,{
    ctrl <- genotype=="ctrl"
    stopifnot(any(ctrl),any(!ctrl))
    change <- vapply(.SD,function(v)mean(log2(v[!ctrl]))-mean(log2(v[ctrl])),0)
    c(list(n_ctrl=sum(ctrl),n_mut=sum(!ctrl)),as.list(setNames(change,groups)))
  },by=.(definition,assay,route,dedup,unit_type,unit),.SDcols=paste0("s_",groups)]
  for (k in contrasts) result[,(paste0(k,"_minus_quiet")):=get(k)-quiet]
  result[,me3_only_minus_active:=me3_only-active]
  result[,me3_only_minus_ub_other:=me3_only-ub_other]
  result
}
effects <- rbind(date_compare(shares,"date"),date_compare(shares,"pair"))
effects[,primary:=assay!="RING1B_adult" | startsWith(unit,"260810")]
value_vars <- c(groups,paste0(contrasts,"_minus_quiet"),"me3_only_minus_active","me3_only_minus_ub_other")
averages <- function(d) {
  d[,{
    stats <- list(n_units=.N)
    for (key in value_vars) {
      x <- .SD[[key]]
      stats[[key]] <- mean(x)
      stats[[paste0(key,"__min")]] <- min(x)
      stats[[paste0(key,"__max")]] <- max(x)
      stats[[paste0(key,"__n_neg")]] <- sum(x<0L)
    }
    stats
  },by=.(definition,assay,route,dedup,unit_type),.SDcols=value_vars]
}
mean_effects <- rbindlist(list(primary=averages(effects[primary==TRUE]),
                               all=averages(effects)),idcol="cohort")
print(mean_effects[definition=="readable" & cohort=="primary" & route=="pairs" & dedup=="unique",
                   .(assay,unit_type,n_units,quiet,me3_only,active,ov_up,ov_down)])
write_precise(effects,file.path(out,"unit_effects.tsv"))
write_precise(mean_effects,file.path(out,"mean_effects.tsv"))
# Keep the actual change in every unit rather than inferring it from
# the small difference between rounded summary numbers.
overlays <- melt(effects,id.vars=c("assay","route","dedup","unit_type","unit","definition"),
                 measure.vars=calls,variable.name="overlay")
paired <- dcast(overlays,assay+route+dedup+unit_type+unit+overlay~definition)
paired[,correction:=readable-historical]
print(paired[,.(largest=max(abs(correction)),sign_changes=sum(sign(historical)!=sign(readable))),by=assay])
write_precise(paired,file.path(out,"overlay_correction.tsv"))
cat("Saved date, pair and duplicate-rule comparisons in",out,"\n")
