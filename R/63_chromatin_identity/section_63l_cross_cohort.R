# 63_chromatin_identity/section_63l_cross_cohort.R
# How do the three unmatched 260812 preparations compare with P12 and adult cohorts?
# Unit    One preparation, same-mark reference group and flank.
# Inputs  63g realignments and 63i / 63i2 reference exclusions.
# Outputs 63_chromatin_identity/{historical,corrected}/{fastq_compare,genotype_chromatin,summary_by_group}.tsv.
# From research/R run   Rscript 63_chromatin_identity/section_63l_cross_cohort.R

source("shared/precision.R")
source("63_chromatin_identity/retention.R")
base <- "63_chromatin_identity"
fq <- read.delim(file.path(base,"tables","fastq_counts.tsv"))
data.table::setDTthreads(1L)
compact <- c("library","mark","stage","label","batch","date","sex_meta","sex_call_data","count_source",
  "core","flank_A","flank_B","dup_frac","retA","retA_lo","retA_hi","retB","retB_lo","retB_hi",
  "stateA","stateB","flag","vsMB","vsMB_lo","vsMB_hi","class2","class2_phi2","verdict",
  "excluded_from_reference","rawcount_retB","rawcount_retB_lo","rawcount_retB_hi",
  "atoh1_ratio","atoh1_call","atoh1_scope","ins_ratio","ins_call","cre_pairs","total_pairs","path")

# 1. An absent within-run comparison motivates a descriptive cross-cohort
# check. Use all P12 references and the final retained adults in 63i or
# 63i2. Tissue, age and perturbation were not recorded for the test set.
compare_cohort <- function(row,full) {
  mark <- sub("_.*","",row$library)
  references <- full[full$mark==mark & (full$stage=="P12" | (full$stage=="adult" & !full$excluded_from_reference)),]
  choices <- list()
  for (stage in c("adult","P12")) {
    for (label in c("ctrl","mut")) {
      ref <- references[references$stage==stage & references$label==label,]
      if (!nrow(ref)) next
      for (flank in c("A","B")) {
        n <- row$col_Ldist+row$col_R+if (flank=="A") row$col_prom else 0
        N <- sum(ref[[paste0("flank_",flank)]])
        fit <- retained_odds(row$col_core,n,sum(ref$core),N)
        choices[[length(choices)+1L]] <- data.frame(library=row$library,
          reference=paste(stage,label,sep="_"),n_ref=nrow(ref),flank=flank,
          core=row$col_core,flank_n=n,ref_core=sum(ref$core),ref_flank=N,
          odds_ratio=fit[1],lo=fit[2],hi=fit[3],row.names=NULL)
      }
    }
  }
  do.call(rbind,choices)
}

# 2. The final historical label relied on adult intervals rounded to
# four significant digits. Record the classification on full precision
# alongside the exact input to that historical decision.
adult_class <- function(c_hi,m_lo) {
  ifelse(c_hi<1 & m_lo>1,"between",
    ifelse(c_hi<1,"mutant_level",ifelse(m_lo>1,"control_level","unresolved")))
}
summary_group <- function(g) {
  ids <- paste(g$mark,g$stage,sub("_.*","",g$count_source),sep="|")
  do.call(rbind,lapply(sort(unique(ids),method="radix"),function(name) {
    s <- g[ids==name,]
    other <- !s$verdict %in% c("consistent","unresolved_sparse","reference_wt")
    text <- if (any(other)) paste(paste(s$library[other],s$verdict[other],sep=":"),collapse="; ") else NA_character_
    data.frame(group=name,n_ctrl=sum(s$label=="ctrl"),n_mut=sum(s$label=="mut"),
      ctrl_consistent=sum(s$label=="ctrl" & s$verdict=="consistent"),
      mut_consistent=sum(s$label=="mut" & s$verdict=="consistent"),
      unresolved_sparse=sum(s$verdict=="unresolved_sparse"),other_verdicts=text)
  }))
}
four <- function(x) as.numeric(sprintf("%.4g",x))

# 3. Follow the Ctrl3 correction through the cross-cohort comparison.
# An intact signal in i18 is a measurement. Without the tissue identity,
# it does not establish what that library's genotype label predicts.
for (version in c("historical","corrected")) {
  out <- file.path(base,version)
  full <- read.delim(file.path(out,"genotype_chromatin_full.tsv"))
  comparison <- do.call(rbind,lapply(seq_len(nrow(fq)),function(i) compare_cohort(fq[i,],full)))
  print(subset(comparison,library==fq$library[2] & flank=="B"))
  write_precise(comparison,file.path(out,"fastq_compare.tsv"))
  g <- full[order(full$group,full$label,full$library,method="radix"),compact]
  for (field in c("xref_ctrl_retB","xref_ctrl_retB_lo","xref_ctrl_retB_hi",
                  "xref_mut_retB","xref_mut_retB_lo","xref_mut_retB_hi")) g[[field]] <- NA_real_
  g$xref_class <- NA_character_
  classes <- list()
  for (id in fq$library) {
    i <- which(g$library==id)
    ref <- comparison[comparison$library==id,]
    ctrl <- subset(ref,reference=="adult_ctrl")
    mut <- subset(ref,reference=="adult_mut")
    stopifnot(identical(ctrl$flank,c("A","B")),identical(mut$flank,ctrl$flank))
    raw <- adult_class(ctrl$hi,mut$lo)
    rounded <- adult_class(four(ctrl$hi),four(mut$lo))
    classes[[id]] <- data.frame(library=id,flank=ctrl$flank,full=raw,four_digits=rounded)
    status <- if (version=="historical") rounded else raw
    k <- if (status[1]==status[2]) status[1] else "flanks_disagree"
    g$xref_class[i] <- k
    g[i,c("xref_ctrl_retB","xref_ctrl_retB_lo","xref_ctrl_retB_hi")] <- ctrl[2,c("odds_ratio","lo","hi")]
    g[i,c("xref_mut_retB","xref_mut_retB_lo","xref_mut_retB_hi")] <- mut[2,c("odds_ratio","lo","hi")]
    opposite <- (g$label[i]=="mut" && k=="control_level") || (g$label[i]=="ctrl" && k=="mutant_level")
    agrees <- (g$label[i]=="ctrl" && k=="control_level") || (g$label[i]=="mut" && k=="mutant_level")
    g$verdict[i] <- if (opposite) "MISMATCH_bap1_cross_cohort_cre_uninformative" else
      if (agrees) "consistent_cross_cohort" else "unresolved_cross_cohort"
    if (opposite && version=="corrected") g$verdict[i] <- "intact_signal_tissue_unknown"
  }
  print(table(g$verdict))
  write_precise(do.call(rbind,classes),file.path(out,"fastq_classification.tsv"))
  write_precise(g,file.path(out,"genotype_chromatin.tsv"))
  write_precise(summary_group(g),file.path(out,"summary_by_group.tsv"))
  cat("Saved",nrow(g),"libraries with cross-cohort descriptions in",out,"\n")
}
