# 22_ubiquitin/section_22j_sensitivity.R
# How much do read filtering, flank size and the alignment reference matter?
# Unit: the share of one H2AK119ub library in each control-defined class.
# Inputs: 22d primary and remapped fragment counts and the territories of 22a–c.
# Outputs: tables/sensitivity with per-library, per-date and across-date results.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22j_sensitivity.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/composition_sensitivity.R")
out <- overlay_root
dir <- file.path(out,"sensitivity")
dir.create(dir,showWarnings=FALSE)
meta <- fread("22_ubiquitin/tables/library_key.tsv",colClasses=list(character="date"))[
           stage=="adult" & mark=="ub",.(srr,public_name=name,date,sex,age,genotype)]
area <- fread(file.path(out,"variant_territory.tsv"))
matched <- c("SRR37101563","SRR37101567","SRR37101568","SRR37101569","SRR37101574","SRR37101575")
stopifnot(all(matched %in% meta$srr), nrow(meta)==12L)

# 22j.1  Reconstruct the same cells on two references ----
# Only the six previously remapped libraries can enter the paired alignment
# comparison. The lab-reference read-filter comparison uses all twelve.
inputs <- receipts <- list()
for (route in c("lab","full")) {
  source <- if (route=="lab") file.path(out,"counts") else file.path(out,"counts/full_reference")
  current <- if (route=="lab") meta else meta[srr %in% matched]
  for (i in seq_len(nrow(current))) {
    run <- current$srr[i]
    record <- readRDS(file.path(source,paste0(current$public_name[i],".rds")))
    # Trimming and depth receipts precede all overlay decisions.
    if (workbook_start) {
      receipt_dir <- if (route=="lab") "counts" else "counts/full_reference"
      file <- file.path("22_ubiquitin/tables",receipt_dir,paste0(current$public_name[i],".rds"))
      record$receipt <- readRDS(file)$receipt
    }
    key <- paste(route,run)
    inputs[[key]] <- cbind(mapping=route,srr=run,record$sensitivity)
    receipts[[key]] <- cbind(mapping=route,srr=run,record$receipt)
  }
}
observed <- rbindlist(inputs)
manifest <- merge(rbindlist(receipts),meta,by="srr")
fwrite(observed,file.path(dir,"variant_counts.tsv.gz"),sep="\t")
write_precise(manifest,file.path(dir,"library_receipts.tsv"))
lab <- observed[mapping=="lab"]
base <- decode_counts(lab[variant=="q30_dedup" & scheme=="main"])
base_territory <- decode_counts(area[scheme=="main"])
setnames(base_territory,"bins","count")
example <- class_shares(base)
cat("Primary control-active shares\n")
print(example$shares[,"active"])

# 22j.2  Vary the MAPQ, duplicate and length criteria ----
# The historical variant table retained all overlay midpoints, even in
# unreadable bins. Primary class contrasts do not use those overlays.
filters <- library_shares <- list()
for (v in sort(unique(lab$variant))) {
  subset <- decode_counts(lab[variant==v & scheme=="main"])
  output <- class_shares(subset)
  overlays <- count_matrix(subset,overlay_names[subset$ovl+1L],overlay_names)
  overlay_values <- overlays[,2:4] / output$depth
  colnames(overlay_values) <- paste0("ov_",overlay_names[2:4])
  shares <- cbind(output$shares,overlay_values)
  filters[[v]] <- long_shifts(class_effects(shares,meta),v)
  library_shares[[v]] <- cbind(data.table(srr=rownames(shares),variant=v),as.data.table(shares),
                               readable_total=output$depth)
}
effects <- rbindlist(filters)
filter_summary <- across_dates(effects)
print(filter_summary[group=="me3_only_minus_quiet"])
write_precise(effects,file.path(dir,"filters_date_effects.tsv"))
write_precise(filter_summary,file.path(dir,"filters_summary.tsv"))
write_precise(merge(rbindlist(library_shares),meta,by="srr"),file.path(dir,"filters_library_shares.tsv"))

# 22j.3  Move the boundary between flanks and quiet bins ----
# Active and Polycomb bins take priority over the flank definition.
flank <- lab[scheme=="flank" & variant=="q30_dedup"]
flank[,c("lab2k","lab20k"):=list(code%%8L,code%/%8L)]
flank_territory <- area[scheme=="flank"]
flank_territory[,c("lab2k","lab20k"):=list(code%%8L,code%/%8L)]
radii <- c(lab2k=2000L,lab=5000L,lab20k=20000L)
areas <- shifts <- list()
for (field in names(radii)) {
  records <- if (field=="lab") base else flank
  territory <- if (field=="lab") base_territory else flank_territory
  values <- class_shares(records,field)
  label <- paste0("flank_",radii[field],"bp")
  shifts[[field]] <- long_shifts(class_effects(values$shares,meta),label)
  column <- if (field=="lab") "count" else "bins"
  by_class <- territory[,.(bp=sum(as.numeric(get(column)))*50),by=field]
  by_class[,class:=class_names[get(field)+1L]]
  by_class[,fraction_of_readable:=ifelse(class=="unreadable",NA_real_,bp/sum(bp[class!="unreadable"]))]
  areas[[field]] <- by_class[,.(flank_bp=unname(radii[field]),class,bp,fraction_of_readable)]
}
flank_effects <- rbindlist(shifts)
write_precise(flank_effects,file.path(dir,"flank_date_effects.tsv"))
write_precise(across_dates(flank_effects),file.path(dir,"flank_summary.tsv"))
write_precise(rbindlist(areas),file.path(dir,"flank_territory.tsv"))

# 22j.4  Separate read remapping from inclusion of newly readable bins ----
# Compare each map with both annotation masks. On the full annotation
# also distinguish bins already readable under the lab mask from bins
# restored only on the full reference. Use the same full-depth denominator.
fx <- observed[scheme=="fullx" & srr %in% matched & variant %in% c("q30_dedup","q1_dedup")]
fx[,c("labfull","lablab"):=list(code%%8L,code%/%8L)]
fx[,hidden:=lablab==7L & labfull!=7L]
sensitivity <- detail <- list()
for (v in c("q30_dedup","q1_dedup")) {
  for (route in c("lab","full")) {
    x <- fx[variant==v & mapping==route]
    prefix <- paste0(ifelse(v=="q30_dedup","","q1__"),route,"_map__")
    for (type in c("lablab","labfull")) {
      values <- class_shares(x,type)
      label <- paste0(prefix,ifelse(type=="lablab","lab_labels","full_labels"))
      sensitivity[[label]] <- long_shifts(class_effects(values$shares,meta),label)
    }
    supported <- x[labfull!=7L]
    classes <- as.vector(t(outer(class_names[1:7],c("labreadable","labhidden"),paste,sep="__")))
    cells <- paste0(class_names[supported$labfull+1L],ifelse(supported$hidden,"__labhidden","__labreadable"))
    counts <- count_matrix(supported,cells,classes)
    share <- counts/rowSums(counts)
    quiet <- share[,"quiet_inter__labreadable"] + share[,"quiet_genic__labreadable"]
    hidden <- share[,"quiet_inter__labhidden"] + share[,"quiet_genic__labhidden"]
    share <- cbind(share,quiet__labreadable=quiet,quiet__labhidden=hidden,
                   all__labhidden=rowSums(share[,endsWith(colnames(share),"labhidden"),drop=FALSE]))
    contrast <- date_shifts(share,meta)
    contrast[,me3_only__labreadable_minus_quiet__labreadable:=me3_only__labreadable-quiet__labreadable]
    label <- paste0(prefix,"full_labels_split")
    sensitivity[[label]] <- long_shifts(contrast,label)
    detail[[label]] <- cbind(data.table(srr=rownames(share),variant=v,mapping=route),as.data.table(share))
  }
}
changes <- rbindlist(sensitivity)
summary <- across_dates(changes)
print(summary[group=="me3_only_minus_quiet"])
write_precise(changes,file.path(dir,"fullmm10_date_effects.tsv"))
write_precise(summary,file.path(dir,"fullmm10_summary.tsv"))
write_precise(merge(rbindlist(detail),meta,by="srr"),file.path(dir,"fullmm10_library_shares_split.tsv"))

# Count each pair of annotations in the same genomic territory.
cross <- area[scheme=="fullx",.(lablab=code%/%8L,labfull=code%%8L,bp=as.numeric(bins)*50)]
full_territory <- cross[,.(bp_full_labels=sum(bp),bp_hidden_by_lab_mask=sum(bp[lablab==7]),
                            bp_lab_readable=sum(bp[lablab!=7])),by=labfull]
lab_territory <- cross[,.(bp=sum(bp)),by=lablab]
full_territory[,class:=class_names[labfull+1L]]
full_territory[,bp_lab_labels:=lab_territory$bp[match(labfull,lab_territory$lablab)]]
full_territory[,fraction_hidden:=bp_hidden_by_lab_mask/bp_full_labels]
cross[,c("lab","full"):=list(paste0("lab_",class_names[lablab+1L]),paste0("full_",class_names[labfull+1L]))]
write_precise(full_territory[,!"labfull"],file.path(dir,"fullmm10_territory.tsv"))
write_precise(dcast(cross,lab~full,value.var="bp",fill=0),file.path(dir,"fullmm10_territory_crosstab_bp.tsv"))
cat("Saved filter, flank and index comparisons in",dir,"\n")
