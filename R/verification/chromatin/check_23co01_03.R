# verification/chromatin/check_23co01_03.R
# Run from research/R with Rscript verification/chromatin/check_23co01_03.R
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("verification/chromatin/coordinate_fields.R")
corrections <- "23_peak_coordinates/tables"
difference <- file.path(corrections,"differences")
evidence <- "verification/chromatin/fields"

# The R reanalysis changed a single input. Require every recorded peak,
# membership, support count and discrete decision to be accounted for,
# with all paired tabular fields listed. For reaggregation use 1e-12
# absolute on log ratios and GLM residuals from the same observations.
study <- "23_active_domains"
a <- file.path(study,"tables")
b <- file.path(corrections,study)
assigned <- "92_provenance/tables/overlay"
peaks <- fread(file.path(difference,"adult_peak_starts.tsv.gz"))
tests <- readRDS("31_panels/tables/adult_tests.rds")
marks <- c(K119ub="H2AK119ub",K27ac="H3K27ac",K27me3="H3K27me3")
for (assay in names(marks)) {
  x <- peaks[mark==marks[[assay]]]
  y <- tests[[assay]][x,on=.(Peak_Chr=chrom,Peak_Start=start,Peak_End=end)]
  stopifnot(nrow(x)==nrow(y),!anyNA(y$Peak_Start),all(x$bed_start==y$Peak_Start-1L),
            all(x$new_width==y$width),all(x$group==c("down","invariant","up")[y$sign+2L]))
  cat(assay,nrow(x),"intervals agree with the independent full-width test export.\n")
}
keys <- fread(file.path(assigned,"full_peak_keys.tsv.gz"))[in_bed==TRUE]
stopifnot(all(keys$overlay_cls==keys$cls),all(keys$corrected_start==keys$start-1L))
cat(nrow(keys),"adult ub BED rows including other chromosomes checked for 24k.\n")

# Confirm the positions from 23co02 independently against the revised
# overlay. Keep only those whose original activity class was 4.
shifted <- fread(file.path(assigned,"shifted_bins.tsv.gz"))[cls=="active"]
for (name in c("active_segments","active_runs")) {
  d <- fread(file.path(difference,paste0(name,".tsv.gz")))
  changed <- d[old_label!=new_label]
  calls <- c("none","up","down","invariant")
  index <- changed[shifted,on=.(chrom,start,end),which=TRUE]
  stopifnot(nrow(changed)==nrow(shifted),!anyNA(index),
            all(calls[changed$old_label[index]+1L]==shifted$old_overlay),
            all(calls[changed$new_label[index]+1L]==shifted$new_overlay))
  print(d[,.(old=uniqueN(old_id),new=uniqueN(new_id),bins=sum(bins),relabeled=sum(bins[old_label!=new_label]))])
}
# Check full covariate and outcome equality on unchanged spans. The
# segment index is specific to each convention. A changed label alone
# does not change the measurements within a span.
intervals <- c("chrom","b0","b1")
for (file in list.files(file.path(b,"profiles"))) {
  old <- readRDS(file.path(a,"profiles",file))
  new <- readRDS(file.path(b,"profiles",file))
  i <- old[new,on=intervals,which=TRUE]
  same <- which(!is.na(i))
  fields <- setdiff(names(old),c("seg","ovl"))
  for (k in fields) if (!identical(old[[k]][i[same]],new[[k]][same]))
    stop("Changed measurement on shared span ",file," ",k)
  stopifnot(sum(old$mut)==sum(new$mut),sum(old$ctrl)==sum(new$ctrl))
  cat(file,length(same),"unchanged spans and",length(fields),"retained fields.\n")
}

# Independently reconstruct the first model design, eligibility and
# scaled slope. Check all retained standard errors against the matrix.
for (folder in c(a,b)) {
  x <- readRDS(file.path(folder,"profiles/pair1.rds"))
  model <- readRDS(file.path(folder,"first_pair_design.rds"))
  keep <- x$ctrl+x$mut>0L
  stopifnot(identical(x$seg[keep],model$included),identical(x$seg[!keep],model$excluded))
  x[,ov_up:=as.numeric(ovl==1L)]
  x[,ov_down:=as.numeric(ovl==2L)]
  x[,ov_inv:=as.numeric(ovl==3L)]
  design <- cbind(1,scale(as.matrix(x[keep,model$table$term,with=FALSE])))
  stopifnot(max(abs(design-model$design))<1e-12,
            max(abs(sqrt(diag(model$covariance))[-1]/log(2)-model$table$se_log2_per_sd))<1e-12)
  print(table(keep))
}

# Holding the scale fixed, reconstruct adjusted and unadjusted excess
# from all saved comparison weights, both original and full paired P12.
check_fit <- function(folder,prior=FALSE) {
  place <- if (prior) file.path(folder,"historical") else folder
  response <- function(d,w) log2(sum(d$mut*w)/sum(d$ctrl*w))+log2(d$depth_ctrl[1]/d$depth_mut[1])
  x <- fread(file.path(place,"matched_excess.tsv"))
  z <- fread(file.path(place,"converse_balance.tsv"))
  delta <- list()
  for (p in 1:4) {
    y <- readRDS(file.path(folder,"profiles",paste0("pair",p,".rds")))
    for (i in which(x$pair==p)) {
      label <- gsub(":up-vs-","_",x$contrast[i],fixed=TRUE)
      f <- paste(p,label,x$method[i],sep="_")
      m <- readRDS(file.path(place,"weights",paste0(f,".rds")))
      t <- y[match(m$focal,y$seg)]
      u <- y[match(m$comparison$seg,y$seg)]
      stopifnot(all(t$ovl==1L),all(u$n_bins==m$comparison$bins))
      delta[[f]] <- response(t,1)-response(u,m$comparison$territory_mass/u$n_bins)-x$excess_adj[i]
    }
    for (i in which(z$pair==p)) {
      f <- paste(p,z$group[i],sep="_")
      m <- readRDS(file.path(place,"converse_weights",paste0(f,".rds")))
      t <- y[match(m$focal,y$seg)]
      u <- y[match(m$comparison,y$seg)]
      stopifnot(all(t$ac_change<=-.5),all(abs(u$ac_change)<=.2))
      delta[[f]] <- response(t,1)-response(u,m$mass/u$n_bins)-z$excess_adj[i]
    }
  }
  cat(place,length(delta),"independently reweighted effects. Maximum absolute residual",
      max(abs(unlist(delta))),"\n")
  stopifnot(max(abs(unlist(delta)))<1e-12)
}
check_fit(b)
check_fit(b,TRUE)

# Check all 23a–i exports with the same experimental keys across starts.
# Splitting segments can change individual strata. Preserve those in
# 23co02 instead of treating segment IDs as stable keys.
id <- list(library_counts="library",reproduce_cells=c("library","cell"),reproduce_pair_effects="pair",
  change_reliability=c("assay","weight"),summary=c("spec","occurrence"),
  summary_from_printed=c("spec","occurrence"),summary_corrections=c("spec","occurrence"),
  ubup_by_class=c("pair","cls","overlay"),solver=c("pair","contrast","method"),
  matched_excess=c("pair","contrast","method"),balance=c("pair","contrast","method","covariate"),
  omissions=c("pair","contrast","method","omitted"),paired_correction=c("pair","contrast","method"),
  converse_balance=c("pair","group"),converse_omissions=c("pair","group","omitted"),
  decomposition=c("pair","comparator","spec"),coefficient_changes=c("pair","model","term"),
  glm_coefficients=c("pair","model","term"),element_level="pair",grid_ub_x_ac=c("pair","ub_q","ac_q"),
  mirror_ac_change=c("pair","overlay","ac_bin"),within_strata_contrasts=c("pair","ub_q","ac_q"),
  sensitivity_covariate_sources=c("pair","variant","method","comparator","term"),
  plot_comparisons=c("pair","question","method","version"),libraries="library",
  v_raw="pair",v_classes=c("pair","cls","overlay"),v_converse=c("pair","group","spec"),
  v_crosscheck=c("part","pair","contrast","spec"),v_extra=c("check","pair"),
  v_strat=c("pair","comparator","spec"),v_glm=c("pair","model","term"))
files <- list.files(b,"[.]tsv$",recursive=TRUE)
fields <- rbindlist(lapply(files,function(file) {
  name <- tools::file_path_sans_ext(basename(file))
  stopifnot(name %in% names(id))
  audit_export(a,b,file,id[[name]])
}))
write_precise(fields,file.path(evidence,"23co_active.tsv"))
print(fields[changed_missing!=0])
effects <- fread(file.path(difference,"active_effects.tsv.gz"))
stopifnot(all(abs(effects$workbook-effects$as_read-effects$change)<1e-12,na.rm=TRUE),
          all(effects$changed_missing==(is.na(effects$as_read)!=is.na(effects$workbook))),
          all(effects$changed_sign==(sign(effects$as_read)!=sign(effects$workbook)),na.rm=TRUE))
print(effects[,.(rows=.N,paired=sum(!is.na(change)),changed_sign=sum(changed_sign,na.rm=TRUE),
                 changed_missing=sum(changed_missing)),by=p12])
cat(length(files),"paired tables and",nrow(fields),"fields plus the interval comparisons checked.\n")
