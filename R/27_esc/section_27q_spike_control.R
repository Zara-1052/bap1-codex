# 27_esc/section_27q_spike_control.R
# Does the compositional analysis recover redistribution in a ChIP
# experiment where a spike-in also measures global change?
# Unit: a group of ESC autosomal bins, library and endpoint convention.
# Inputs: 27i input-adjusted spike factors, 27o territory and 27p counts.
# Outputs: tables/composition/{nonvector,ev1,ev2}/ paired effects,
# cross-pair alternatives, scale checks and background assumptions.
# Working directory: research/R
# Rscript 27_esc/section_27q_spike_control.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("27_esc/composition_groups.R")
root <- "27_esc/tables"
out <- file.path(root,"composition")
scale <- fread(file.path(root,"calibration/conway_ev_scales.tsv"))
sets <- fread(file.path(out,"peak_sets.tsv"))
territory <- readRDS(file.path(out,"territory.rds"))
group_key <- membership_key(class_names)
masks <- c("esc","lab","gaps")
modes <- c("all","unique")
fwrite(cbind(code=0:31,as.data.table(group_key)),file.path(out,"group_key.tsv"),sep="\t")

# 27q.1  Follow one WT H2AK119ub library on both scales ----
# The global change disappears when we divide by the total number of
# readable mouse fragments. Mouse spike calibration instead uses fly
# reads in the IP and the mouse-to-fly ratio of its assigned input.
ip <- scale[mark=="ub" & cell=="vec_wt" & rep==1L]
counts <- readRDS(file.path(out,"nonvector/counts.rds"))
cell_totals <- apply(counts[ip$gsm,"all","esc",,,],3L,sum)
measured <- as.vector(cell_totals%*%group_key)
names(measured) <- colnames(group_key)
print(measured)
cat("Domain share",measured["me3_only"]/measured["readable"],"calibrated domain signal",
    measured["me3_only"]*1e6/(ip$fly_only*ip$control_ratio),"\n")

# 27q.2  Pool over chromosomes and strata within a library ----
# Keep total unreadable coverage but leave its share undefined. Nested
# summaries such as quiet_deep do not contribute to the denominator twice.
for (variant in sets$source) {
  folder <- file.path(out,variant)
  counts <- readRDS(file.path(folder,"counts.rds"))
  stopifnot(identical(dimnames(counts)$gsm,scale$gsm))
  area <- territory[source_id==variant,.(bp=sum(as.numeric(bp))),by=.(mask,class_code,overlay)]
  setorder(area,mask,class_code,overlay)
  rows <- list()
  for (definition in masks) {
    bp <- as.vector(area[mask==definition,bp]%*%group_key)
    for (method in modes) {
      by_cell <- apply(counts[,method,definition,,,],c(1L,4L),sum)
      by_group <- by_cell%*%group_key
      for (i in seq_len(nrow(scale))) {
        r <- scale[i]
        keep <- by_group[i,"readable"]
        stopifnot(sum(by_group[i,class_names[1:7]])==keep,
                  by_group[i,"quiet"]==sum(by_group[i,c("quiet_deep","quiet_near")]))
        n <- as.numeric(by_group[i,])
        groups <- colnames(group_key)
        rows[[paste(definition,method,i)]] <- cbind(r[,.(gsm,title,cell,mark,rep)],
          data.table(mode=method,mask=definition,group=groups,n,readable=keep,
               share=ifelse(groups=="unreadable",NA_real_,n/keep),
               territory_bp=bp,territory_share=ifelse(groups=="unreadable",NA_real_,bp/bp[groups=="readable"]),
               rx_factor=r$rx_factor,fly_ip=r$fly_only,cal_rx=n*r$rx_factor,cal_fly=n*1e6/r$fly_only))
      }
    }
  }
  libraries <- rbindlist(rows)
  libraries[,cal_rx_per_mb:=cal_rx/(territory_bp/1e6)]
  control <- libraries[mark=="input",.(cell,mode,mask,group,input_share=share)]
  stopifnot(!anyDuplicated(control,by=c("cell","mode","mask","group")))
  libraries[control,on=c("cell","mode","mask","group"),input_share:=i.input_share]
  libraries[,enrich:=share/input_share]
  write_precise(libraries,file.path(folder,"library_shares.tsv"))

  # 27q.3  Compare KO with WT within each submitted pair ----
  # Most arms have two IP pairs. The input comparison has only one.
  paired <- library_pairs(libraries)
  effects <- paired[,.(mark,pair=paste0("rep",rep),wt=gsm_wt,ko=gsm_ko,mode,mask,group,
      n_wt,n_ko,share_wt,share_ko,log2_share=log2(share_ko/share_wt),
      log2_rx=log2(cal_rx_ko/cal_rx_wt),log2_fly=log2(cal_fly_ko/cal_fly_wt),
      log2_enrich=log2(enrich_ko/enrich_wt),rx_per_mb_wt=cal_rx_per_mb_wt,rx_per_mb_ko=cal_rx_per_mb_ko)]
  stopifnot(nrow(effects)*2L==nrow(libraries[group!="unreadable"]))
  keys <- c("mark","mode","mask","group")
  summary <- unique(effects[,..keys])
  for (measure in c("log2_share","log2_rx","log2_fly","log2_enrich")) {
    group_summary <- effects[,.(mean=mean(get(measure)),min=min(get(measure)),max=max(get(measure))),by=keys]
    setnames(group_summary,c("mean","min","max"),paste(measure,c("mean","min","max"),sep="_"))
    summary <- merge(summary,group_summary,by=keys)
  }
  print(effects[mark=="ub" & mode=="all" & mask=="esc" & group %in% c("me3_only","active","quiet","readable"),
        .(pair,group,log2_share,log2_rx)])
  write_precise(effects,file.path(folder,"pair_effects.tsv"))
  write_precise(summary,file.path(folder,"effect_summary.tsv"))

  # 27q.4  Which differences depend on the pairing and on the input? ----
  # Deliberately cross both pair labels for ub and H3K27me3. The input
  # still belongs to its own genotype. The input-like fraction assumes
  # that all signal beyond 25 kb comes from nonspecific coverage.
  selected <- libraries[mode=="all" & mask=="esc" & mark %in% c("ub","tri") &
                           group %in% c("me3_only","quiet","active","flank","quiet_deep")]
  crossed <- library_pairs(selected,by_number=FALSE)
  crossed[,`:=`(log2_share=log2(share_ko/share_wt),log2_rx=log2(cal_rx_ko/cal_rx_wt))]
  by_group <- dcast(crossed,mark+gsm_wt+gsm_ko+rep_wt+rep_ko~group,value.var=c("log2_share","log2_rx"))
  setnames(by_group,c("gsm_wt","gsm_ko","rep_wt","rep_ko"),c("wt","ko","wt_rep","ko_rep"))
  fields <- grep("^log2",names(by_group),value=TRUE)
  setnames(by_group,fields,sub("^(log2_[a-z]+)_(.*)$","\\2_\\1",fields))
  by_group[,same_submission:=wt_rep==ko_rep]
  by_group[,"me3_only-quiet":=me3_only_log2_share-quiet_log2_share]
  write_precise(by_group,file.path(folder,"cross_pairs.tsv"))
  fractions <- libraries[mode=="all" & mask=="esc" & group=="quiet_deep" & mark!="input",
      .(gsm,title,cell,mark,rep,share,input_share,input_like_fraction_f=enrich,cal_rx_per_mb)]
  write_precise(fractions,file.path(folder,"background_fraction.tsv"))

  # 27q.5  Separate all-contig, autosomal and readable changes ----
  readable <- effects[mode=="all" & mask=="esc" & group=="readable" & mark!="input"]
  a <- scale[match(readable$wt,gsm)]
  b <- scale[match(readable$ko,gsm)]
  audit <- readable[,.(mark,pair,log2_rx_readable=log2_rx,
      log2_rx_astra=log2(b$rx/a$rx),
      log2_autosome_over_allmouse=log2((b$autosomes/b$mouse_only)/(a$autosomes/a$mouse_only)),
      log2_readable_over_autosome=log2((n_ko/b$autosomes)/(n_wt/a$autosomes)))]
  stopifnot(max(abs(audit$log2_rx_readable-audit$log2_rx_astra-audit$log2_autosome_over_allmouse-
                     audit$log2_readable_over_autosome))<1e-12)
  write_precise(audit,file.path(folder,"spike_scale_check.tsv"))
}
cat("Saved calibration, share and input-adjusted changes in",out,"\n")
