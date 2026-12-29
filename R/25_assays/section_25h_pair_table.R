# 25_assays/section_25h_pair_table.R
# Which losses remain after allowing the same scaling in quiet chromatin?
# Unit: a numbered pair within a collection or a group of such pairs.
# Inputs: 25f library and unit effects and the 25g diagnostics.
# Outputs: tables/pairs/ raw and adjusted pair comparisons, changes in
# percentage points, dilution predictions and the primary RING1B subset.
# Working directory: research/R
# Rscript 25_assays/section_25h_pair_table.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("25_assays/excess_share.R")
root <- assay_root
out <- file.path(root,"pairs")
dir.create(out,showWarnings=FALSE)
effects <- fread(file.path(root,"share/unit_effects.tsv"))
shares <- fread(file.path(root,"share/library_shares.tsv"))
territory <- fread(file.path(root,"share/territory_shares.tsv"))
diagnostic <- fread(file.path(root,"excess/snr_diagnostic.tsv"))
detail <- fread(file.path(root,"excess/signal_fraction_pairs.tsv"))
hox <- fread(file.path(root,"excess/hox_pair_effects.tsv"))
hox_lib <- fread(file.path(root,"excess/hox_library_shares.tsv"))
reference <- "H2AK119ub_adult_reference"
classes <- c("quiet_inter","quiet_genic","quiet","flank","ub_other","active","bivalent","me3_only","ov_up","ov_down")
adjust <- c("me3_only","active","bivalent","ub_other","ov_up","ov_down")
id <- c("assay","route","unit")

# 25h.1  Join the same unit across diagnostics ----
# Inspect both unrounded estimates and the numbers reread by the report.
# Only the primary two-mate analysis has Hox and joint-cell measurements.
# Retain read-1 rows without those values. A missing estimate is not zero.
combine_units <- function(release_id) {
  basis <- if(release_id=="readable") "readable" else "historical"
  e <- effects[definition==basis & unit_type=="pair" & dedup=="unique",c(id,classes),with=FALSE]
  s <- diagnostic[release==release_id & unit_type=="pair"]
  s[,c("assay","route"):=tstrsplit(assay,"|",fixed=TRUE)]
  h <- copy(hox)
  closure <- detail[quantity=="me3_only",.(assay,unit=pair,closure_me3_only,route="pairs")]
  if (release_id=="reported") {
    e[assay!=reference,(classes):=lapply(.SD,reported,6L),.SDcols=classes]
    s <- displayed(s,c("R_quiet",paste0("adj_",adjust)),5L)
    h <- displayed(h,c("R_hox","log2_share_ratio"),5L)
    closure[,closure_me3_only:=reported(closure_me3_only,5L)]
  }
  e[,me3_only_minus_quiet:=me3_only-quiet]
  e[,me3_only_minus_quiet_inter:=me3_only-quiet_inter]
  e[,me3_only_minus_quiet_genic:=me3_only-quiet_genic]
  e[,quiet_genic_minus_quiet_inter:=quiet_genic-quiet_inter]
  e[,me3_only_minus_active:=me3_only-active]
  e[,ov_down_minus_quiet:=ov_down-quiet]
  h <- h[,.(assay,unit=pair,route="pairs",hox=log2_share_ratio,R_hox)]
  stopifnot(!anyDuplicated(e,by=id),!anyDuplicated(s,by=id),!anyDuplicated(h,by=id))
  z <- merge(e,h,by=id,all.x=TRUE)
  z[,hox_minus_quiet:=hox-quiet]
  for (k in c("ub_other","ov_up","bivalent","ov_down","hox"))
    z[,(paste0(k,"_minus_active")):=get(k)-active]
  # The excess is interpreted only when control enrichment is at least
  # 1.5-fold. Report all raw measurements, regardless of this cutoff.
  for (k in adjust)
    s[get(paste0("unstable_",k))==TRUE,(paste0("adj_",k)):=NA_real_]
  diagnostics <- c(id,"R_quiet",paste0("adj_",adjust))
  z <- merge(z,s[,..diagnostics],by=id,all.x=TRUE)
  z[,adj_hox:=positive_log_ratio(R_hox,R_quiet)]
  z <- merge(z,closure,by=id,all.x=TRUE)
  z[,quiet_minus_closure:=quiet-closure_me3_only]
  stopifnot(nrow(z)==nrow(e),all(is.na(z$hox)==(z$route!="pairs")))
  z
}
versions <- c("readable","historical","reported")
pairs <- rbindlist(setNames(lapply(versions,combine_units),versions),idcol="release")
pairs[,primary:=assay!="RING1B_adult" | startsWith(unit,"260810")]
print(pairs[release=="readable" & route=="pairs" & assay=="RING1B_adult",
            .(unit,primary,quiet,me3_only,hox,R_quiet,adj_hox,adj_ov_up,adj_ov_down)])
write_precise(pairs,file.path(out,"pair_table.tsv"))
check <- merge(displayed(hox,c("e_ctrl","e_mut","log2_share_ratio","R_hox"),5),
               pairs[release=="reported" & route=="pairs",.(assay,unit,R_quiet,adj_hox)],
               by.x=c("assay","pair"),by.y=c("assay","unit"))
write_precise(check,file.path(out,"hox_check.tsv"))

# 25h.2  Show the original mixed-date RING1B summary only as a sensitivity ----
# The current summary retains all labelled mutants from 260810.
fields <- setdiff(names(pairs),c(id,"release","primary","R_hox","R_quiet"))
summarize_units <- function(x) {
  y <- melt(x,id.vars=c("release","assay","route"),measure.vars=fields,variable.name="quantity")
  y[is.finite(value),.(mean=mean(value),min=min(value),max=max(value),n_negative=sum(value<0),n_units=.N),
    by=.(release,assay,route,quantity)]
}
key <- rbindlist(list(primary=summarize_units(pairs[primary==TRUE]),all=summarize_units(pairs)),idcol="cohort")
print(key[release=="readable" & route=="pairs" & cohort=="primary" &
            quantity %in% c("adj_ov_up","adj_hox","me3_only_minus_quiet")])
write_precise(key,file.path(out,"key_numbers.tsv"))
hox_lib[,date:=sub("_p.*","",pair)]
by_date <- rbindlist(lapply(c("full","reported"),function(v) {
  x <- copy(hox_lib)
  if(v=="reported") x[,s_hox:=reported(s_hox,6)]
  x[,.(version=v,n_ctrl=sum(genotype=="ctrl"),n_mut=sum(genotype=="mut"),
       hox_log2_share_ratio=mean(log2(s_hox[genotype=="mut"]))-mean(log2(s_hox[genotype=="ctrl"]))),by=.(assay,date)]
}))
write_precise(by_date,file.path(out,"hox_date_effects.tsv"))

# 25h.3  Compare percentage-point changes and the dilution model ----
# A different null model makes every class without a local gain lose the
# same fraction of its original share. Calibrate that fraction to quiet.
changes <- dilution <- list()
for (v in versions) {
  basis <- if(v=="readable") "readable" else "historical"
  d <- shares[definition==basis & route=="pairs" & dedup=="unique"]
  if (v=="reported") {
    take <- paste0("s_",classes)
    d[assay!=reference,(take):=lapply(.SD,reported,6L),.SDcols=take]
  }
  for (cohort in c("all","primary")) {
    sub <- if(cohort=="primary") d[assay!="RING1B_adult" | date=="260810"] else d
    changes[[paste(v,cohort)]] <- rbindlist(lapply(classes,function(k) {
      sub[,{
        x <- get(paste0("s_",k))
        c <- mean(x[genotype=="ctrl"])
        m <- mean(x[genotype=="mut"])
        list(release=v,group=cohort,class=k,ctrl_mean_share_pct=100*c,mut_mean_share_pct=100*m,
             change_pct_points=100*(m-c))
      },by=assay]
    }))
  }
  ref <- d[assay==reference]
  per_pair <- ref[,.(ratio=s_quiet[genotype=="mut"]/s_quiet[genotype=="ctrl"]),by=pair]
  lambda <- exp(mean(log(per_pair$ratio)))
  t <- territory[definition==basis,setNames(fraction,group)]
  if (v=="reported") t[] <- reported(t,6)
  observed <- diagnostic[release==v & unit_type=="pair" & assay==paste0(reference,"|pairs")]
  dilution[[v]] <- rbindlist(lapply(c("quiet","me3_only","bivalent"),function(k) {
    avg <- ref[genotype=="ctrl",mean(get(paste0("s_",k)))]
    ratios <- observed[[paste0("R_",k)]]
    if (v=="reported") ratios <- reported(ratios,5)
    data.table(class=k,lambda=lambda,expected_R_dilution=(lambda*avg-t[k])/(avg-t[k]),
               observed_mean_R=mean(ratios))
  }))
}
print(dilution$readable)
write_precise(rbindlist(changes),file.path(out,"share_change_pp.tsv"))
write_precise(rbindlist(dilution,idcol="release"),file.path(out,"dilution_check.tsv"))
cat("Saved unadjusted and conditional effects in",out,"\n")
