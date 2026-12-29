# Rscript verification/rna/check_65_cross_reports.R (mariner_env).
# Compare the archives at their own display precision. Unrounded data
# are compared separately in check_65_cross_models.R.
source("verification/rna/crossmark_checks.R")
calibration <- read_cross("calibration.tsv")
read_model <- function(coord,quality,name,base) {
  read_cross(base,file.path(cross,"models",paste(coord,quality,sep="_"),name))
}
gather <- function(coord,quality,base) {
  do.call(rbind,lapply(panels$analysis,function(name) read_model(coord,quality,name,base)))
}
audit_fields <- c("median_logFC","frac_logFC_pos","norm_offset_vs_full","spearman_vs_lab_dConc")
for (coord in c("lab","bed")) {
  original <- coord=="lab"
  rebuilt <- file.path(replay,if (original) "models" else "corrected_models")
  for (quality in c("q15","q0")) {
    source <- if (original) audit else file.path(rebuilt,quality,"results")
    expected <- read_cross(paste0("factorial_summary_",quality,".tsv"),source)
    d <- gather(coord,quality,"factorial.tsv")
    d <- round65(round65(d,audit_fields,3),"up_over_down",2)
    check(d[names(expected)],expected,paste(coord,quality,"all reported fits"))
    expected <- read_cross(paste0("calibration_",quality,".tsv"),source)
    d <- calibration[calibration$coordinate==coord & calibration$variant==quality,]
    d <- round65(d,c("median_my_minus_lab_dConc","pearson_dConc","pearson_Conc_ctrl",
                      "lab_median_dConc","my_median_dConc"),4)
    d <- round65(d,"median_ConcCtrl_offset",3)
    check(d[names(expected)],expected,paste(coord,quality,"calibration"))
    for (name in panels$analysis) {
      path <- file.path(cross,"models",paste(coord,quality,sep="_"),name)
      x <- readRDS(file.path(path,"input.rds"))
      fits <- readRDS(file.path(path,"factorial.rds"))
      peak <- data.frame(peak_id=x$lab$peak_id,lab_Fold=x$lab$Fold,lab_dConc=x$lab$dConc,lab_FDR=x$lab$FDR)
      for (arm in names(fits)) {
        fit <- fits[[arm]]
        d <- fit$values
        fold <- if (fit$engine=="edgeR") d$logFC else d$log2FoldChange
        q <- if (fit$engine=="edgeR") d$FDR else d$padj
        q[is.na(q)] <- 1
        peak[[paste0(arm,"_logFC")]] <- round(fold,4)
        peak[[paste0(arm,"_FDR")]] <- signif(q,4)
      }
      expected <- read_cross(paste0("per_peak_",name,"_",quality,".tsv.gz"),source)
      check(peak,expected,paste(coord,name,quality,"all displayed peaks"),
            hits=grep("_FDR$",names(peak),value=TRUE),signed=grep("_(Fold|dConc|logFC)$",names(peak),value=TRUE))
    }
  }

  # The independent correction uses peak and bin endpoints together.
  d <- gather(coord,"q15","bulk.tsv")
  use <- grepl("_quiet_bed_",d$arm)
  quiet <- grepl("_quiet_",d$arm)
  d <- d[!quiet | (use==!original),]
  d$arm <- sub("_quiet_bed_","_quiet_",d$arm,fixed=TRUE)
  d <- round65(d,audit_fields,3)
  for (group in c("quiet","alternative")) {
    source <- if (original) audit else file.path(rebuilt,group,"results")
    file <- if (group=="quiet") "quiet_arm_summary.tsv" else "deseq_alt_summary.tsv"
    expected <- read_cross(file,source)
    selected <- if (group=="quiet") startsWith(d$arm,"E_") else startsWith(d$arm,"D_")
    check(d[selected,names(expected)],expected,paste(coord,group,"post hoc fits"),key=c("analysis","arm"))
  }

  # The reviewer displayed median ratios of group means separately
  # from the model's fitted genotype coefficient.
  for (filtered in c(FALSE,TRUE)) {
    variant <- if (filtered) "review_filtered" else "review"
    file <- if (filtered) "specificity_filtered.tsv" else "specificity_unfiltered.tsv"
    directory <- if (original) review else file.path(rebuilt,variant,"results")
    expected <- read_cross(if (filtered) "deseq_refs_verify_indepfilter.tsv" else "deseq_refs_verify.tsv",directory)
    d <- do.call(rbind,lapply(panels$analysis[c(2,1)],function(name) {
      rbind(read_model(coord,"q15",name,file),read_model(coord,"q0",name,file))
    }))
    d <- round65(d,c("median_log2_ratio","frac_pos"),3)
    check(d[names(expected)],expected,paste(coord,variant,"all references"))
    if (original) {
      depth <- subset(d,reference=="depth" & design=="g")
      recovered <- if (filtered) c(748,691,1573,1576) else c(559,535,1375,1390)
      down <- if (filtered) c(40,40,68,68) else c(34,31,60,60)
      keys <- c("overlap_up","overlap_down","lab_up","lab_down","opposite_calls","ratio_pearson")
      observed <- round65(depth[keys],"ratio_pearson",4)
      reference <- data.frame(overlap_up=recovered,overlap_down=down,lab_up=c(763,763,1599,1599),
        lab_down=c(40,40,70,70),opposite_calls=0,ratio_pearson=c(.996,.9923,.9734,.9723))
      check(observed,reference,paste(variant,"source log"))
    }
  }
}
report <- subset(read_cross("call_comparison.tsv"),coordinate=="lab")
expected <- read_cross("claims_table.tsv",audit)
fields <- c("depth_median_logFC","depth_frac_pos","quiet_dg_median_logFC","tmm_offset_vs_depth")
check(round65(report[names(expected)],fields,3),expected,"complete claim table")
co <- subset(read_cross("colocation.tsv"),coordinate=="lab" & precision=="stored")
expected <- read_cross("colocalization.tsv",audit)
check(round65(co[names(expected)],c("frac_up","frac_down"),4),expected,"paired classes",
      key=c("other","arm","h3k27ac_class"))
stopifnot(nrow(read_cross("colocation_changes.tsv"))==0L)
report_cross("reports")
