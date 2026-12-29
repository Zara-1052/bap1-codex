# verification/chromatin/check_28k.R
# Discrete checks on all corrected membership and call counts, equality
# of the fixed sampled locations, changed support in paired tables and
# round-trip effects. Thresholds and source signatures are exact. A
# 1e-13 delta bound covers the second subtraction of stored log ratios.
# Working directory: research/R
# Rscript verification/chromatin/check_28k.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
base <- "28_specificity/tables"
root <- file.path(base,"changes")
claims <- fread(file.path(root,"estimate_changes.tsv"),na.strings="NA")
ledger <- list()
for (name in unique(claims$contrast)) {
  folder <- file.path(root,name)
  for (tag in unique(claims[contrast==name,table])) {
    totals <- claims[contrast==name & table==tag]
    a <- fread(file.path(folder,paste0(tag,".tsv.gz")),na.strings="NA")
    for (j in seq_len(nrow(totals))) {
      line <- totals[j]
      old <- a[[paste0(line$field,"_before")]]
      new <- a[[paste0(line$field,"_after")]]
      dif <- a[[paste0(line$field,"_delta")]]
      valid <- complete.cases(old,new)
      stopifnot(nrow(a)==line$rows,sum(valid)==line$estimable,
        sum(xor(is.na(old),is.na(new)))==line$changed_support,
        sum(sign(old[valid])!=sign(new[valid]))==line$changed_sign,
        all(is.na(dif)==!valid),all(abs(dif[valid]-(new-old)[valid])<1e-13),
        all(abs(dif[valid])<=line$max_abs_difference+1e-13))
    }
  }
  if (!file.exists(file.path(folder,"tail_assignments.tsv.gz"))) next
  t <- fread(file.path(folder,"tail_assignments.tsv.gz"))
  b <- fread(file.path(folder,"band_assignments.tsv.gz"))
  flagged <- fread(file.path(folder,"changed_peak_calls.tsv.gz"))
  p <- fread(file.path(folder,"population.tsv"))
  paired <- fread(file.path(folder,"selection.tsv.gz"))
  paired[,id:=paste(universe,subset,tmin,cre,ref,sep="_")]
  if (!"draw" %in% names(paired)) paired[,draw:=ifelse(null=="peaks","-","pooled")]
  key <- c("id","null","draw","weighting","rank","sel","held","tail","direction")
  y <- merge(t,paired,by=key)
  stopifnot(!anyDuplicated(t,by=key),nrow(y)==nrow(t),nrow(y)==nrow(paired),
      all(y$before==y$n_selected_before),all(y$after==y$n_selected_after))
  for (x in list(t,b,p)) stopifnot(all(x$lost+x$retained==x$before),all(x$gained+x$retained==x$after),
                     all(x$unchanged_address+x$moved==x$retained))
  if(name=="mask_fixed") stopifnot(all(p$moved==0L),all(t$moved==0L))
  positions <- b[set=="peaks"]
  stopifnot(nrow(flagged)==sum(positions$lost+positions$gained))
  z <- dcast(flagged,id+band+draw+test~transition,value.var="peak",fun.aggregate=length)
  changed <- positions[lost+gained>0L]
  total <- merge(changed,z,by=c("id","band","draw","test"))
  stopifnot(nrow(total)==nrow(z),nrow(total)==nrow(changed),
            all(total$enter==total$gained),all(total$leave==total$lost))
  key <- c("id","draw","test","band")
  v <- fread(file.path(folder,"split_bands.tsv.gz"))
  v[,c("id","test"):=list(paste(universe,subset,tmin,cre,ref,sep="_"),paste(sel,direction))]
  if (!"draw" %in% names(v)) v[,draw:="pooled"] else v[,band:="primary"]
  all <- merge(positions,v,by=key)
  stopifnot(nrow(all)==nrow(v),nrow(all)==nrow(positions),
            all(all$before==all$n_called_before),all(all$after==all$n_called_after))
  ledger[[name]] <- data.table(contrast=name,tails=nrow(t),bands=nrow(v),
      changed_peak_rank_sets=t[null=="peaks",sum(lost+gained>0)],switch_calls=nrow(flagged))
}
stats <- rbindlist(ledger)
print(stats)
write_precise(stats,"verification/chromatin/28_selection_checks.tsv")

# The original report said no quiet windows reached the upper half.
# Count any non-empty split separately from a supported mean (n >=20).
presence <- fread(file.path(root,"upper_half_support.tsv"))
for (version in unique(presence$release)) {
  d <- fread(file.path(base,version,"density/density_strata.tsv"),na.strings="NA")
  high <- d[decile>=5 & grepl("_no_ub_peak$",set),.(n_all=sum(n),n_eligible=sum(is.finite(held_set_excess))),
      by=.(ref,null=sub("_no_ub_peak","",set),width=readable_bp_version)]
  check <- merge(presence[release==version],high,by=c("ref","null","width"))
  stopifnot(nrow(check)==8L,all(check$n_all==check$assignments),all(check$supported_cells==check$n_eligible))
}
print(presence[ref=="q01" & release=="local" & width=="original_nominal_bp"])
counts <- rbindlist(lapply(c("local","corrected"),function(x) {
  d <- fread(file.path(base,x,"placement/quiet_runs.tsv"))
  d[space=="q01",.(version=x,runs=sum(runs),uninterrupted=sum(uninterrupted),bp=50*sum(bins)/sum(uninterrupted))]
}))
print(counts)
stopifnot(counts[version=="local",runs]==31096L,counts[version=="corrected",runs]==31095L,
          counts[version=="corrected",uninterrupted]==1915128L,round(counts[version=="corrected",bp])==487L)
write_precise(counts,"verification/chromatin/28_quiet_run_audit.tsv")
cat(nrow(claims),"paired summary fields and all release-specific memberships accounted for.\n")
