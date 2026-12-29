# 24_normalization/section_24nj_candidate_scales.R
# What assumption lets each method turn a library share into a level?
# Unit is a library on a log2 scale relative to readable depth.
# Inputs are 24nc count matrices and 24nf–h percentile, TMM, distribution
# and IgG measurements. Outputs are tables/library_scales*.tsv and the
# eligibility, normalization windows and split estimates in tables/anchors/.
# Working directory is research/R
# Rscript 24_normalization/section_24nj_candidate_scales.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/anchors_for_scaling.R")
root <- peak_result_dir("24_normalization","tables")
out <- file.path(root,"anchors")
dir.create(out,showWarnings=FALSE)
background <- readRDS(file.path(root,"igg_regions.rds"))
peaks <- readRDS(file.path(root,"peaks.rds"))
q <- c(.005,.01,.05)

# 24nj.1  Fix the convention ----
# A scale of a means count / N times 2^a. The sign is opposite the
# log of a size factor. Depth itself has multiplier one and a=0.
for (release in names(suffixes)) {
  roster <- fread(table_file(root,"library_counts",release),colClasses=list(character="unit"))
  percentile <- fread(table_file(root,"lab_percentile",release),na.strings=c("NA",""))
  factors <- fread(table_file(root,"r_factors",release),na.strings=c("NA",""))
  groups <- unique(roster[mark!="input",.(system,mark)])
  results <- list()
  for (i in seq_len(nrow(groups))) {
    tissue <- groups$system[i]
    assay <- groups$mark[i]
    id <- paste(tissue,assay,sep="_")
    lib <- roster[system==tissue & mark==assay]
    a <- lib[,.(name,system,mark,unit,genotype,N)]
    grids <- readRDS(bin_file(root,tissue))
    profile <- readRDS(matrix_file(root,tissue,assay,release))
    N <- lib$N
    stopifnot(identical(lib$name,colnames(profile$kb10)),all(N==colSums(profile$kb10)))
    lp <- percentile[match(lib$name,name)]
    rf <- factors[match(lib$name,name)]
    stopifnot(identical(lp$name,lib$name),identical(rf$name,lib$name))
    a[,M1_depth:=0]
    a[,M2a_lab_tracks:=if ("a_lab_track" %in% names(lp)) lp$a_lab_track else NA_real_]
    a[,M2b_lab_rule_fragments:=lp$a_lab_frag]
    for (field in grep("^a_M",names(rf),value=TRUE)) a[,(substring(field,3L)):=rf[[field]]]
    a[,csif_QC:=rf$csif_QC]

    # 24nj.2  Compare ubiquitous signal with distant background ----
    # M5 requires a nonzero count in every library. M6a uses only
    # quiet bins >100 kb from a control core peak. M6b additionally
    # excludes a 10 kb band around every tested H2AK119ub full peak.
    usable <- grids$kb10$rf>=.5
    median_ratio <- ratio_scale(profile$kb10[usable,,drop=FALSE])
    eligible_ratio <- which(usable)[median_ratio$used]
    a[,M5_median_ratio_bins10k:=log2(N/median_ratio$factors)]
    a[,M6a_unmarked_far100:=-log2(lib$n_far100/N)]
    a[,M6b_unmarked_far100_noDB:=-log2(lib$n_far100_nodb/N)]
    cat(release,id,length(eligible_ratio),"10 kb bins support the geometric means\n")

    # 24nj.3  Derive a lower-tail background estimate ----
    # For each shape divide the observed library fraction by the
    # normalized background fraction. The lower tail constrains how
    # much library mass could follow this shape if the model were true.
    key <- block_id(grids$kb,100L)
    mass <- as.numeric(rowsum(grids$kb$rf,key,reorder=FALSE))
    rf100 <- mass/tabulate(key)
    shapes <- list(territory=mass)
    if (tissue=="adult") {
      stopifnot(identical(background$kb100$chrom,grids$kb100$chrom),
                all(background$kb100$start==grids$kb100$start))
      shapes$IgG1 <- background$kb100$IgG1
      shapes$IgG2 <- background$kb100$IgG2
    } else {
      input <- readRDS(matrix_file(root,"esc","input",release))
      for (gt in c("ctrl","mut"))
        shapes[[paste0("input_",gt)]] <- input$kb100[,input$libraries$genotype==gt]
    }
    definitions <- list()
    for (shape in names(shapes)) {
      b <- background_bound(profile$kb100,shapes[[shape]],rf100,q)
      definitions[[shape]] <- list(shape=shapes[[shape]],eligible=b$used,floor=b$floor,bound=b$value)
      for (j in seq_along(q)) {
        rate <- -log2(b$value[j,])
        label <- paste0("M8_bound_",shape,"_q",q[j])
        if (startsWith(shape,"input_")) {
          own <- paste0("M8_bound_input_own_q",q[j])
          if (!own %in% names(a)) a[,(own):=NA_real_]
          same <- which(a$genotype==sub("^input_","",shape))
          set(a,i=same,j=own,value=rate[same])
        }
        a[,(label):=rate]
      }
    }

    # 24nj.4  Hold out dates while selecting stable 10 kb regions ----
    # Each adult split fits on two dates and estimates the factor in
    # all other dates. ESC M9a reuses controls for stability estimation.
    stable <- list()
    for (rule in c("M9a","M9b")) {
      fit <- held_scales(profile$kb10,grids$kb10,peaks[[id]],lib,rule)
      stable[[rule]] <- fit
      a[,(paste0(rule,"_invariant_heldout")):=fit$scale]
      counts <- vapply(fit$choices,function(x)sum(x$design$use),integer(1L))
      cat(tissue,assay,rule,"invariant bins",paste(counts,collapse=","),"\n")
    }
    saveRDS(list(ids=lib$name,ratio_bins=eligible_ratio,rf100=rf100,shapes=definitions,splits=stable),
          file.path(out,paste0(id,suffixes[[release]],".rds")))
    results[[id]] <- a
  }
  table <- rbindlist(results,fill=TRUE)
  write_precise(table,table_file(root,"library_scales",release))

  # The affected inputs in the historical case are the plotted track
  # totals and their date assignments. No fragment p99 changed in 24nf.
  if (release=="main") for (scenario in c("rounding","registered","combined")) {
    revised <- copy(table)
    values <- fread(file.path(root,paste0("lab_percentile_",scenario,".tsv")),na.strings=c("NA",""))
    revised[values,on="name",`:=`(M2a_lab_tracks=i.a_lab_track,M2b_lab_rule_fragments=i.a_lab_frag)]
    write_precise(revised,file.path(root,paste0("library_scales_",scenario,".tsv")))
  }
}
cat("Saved normalization factors and their contributing regions in",root,"\n")

