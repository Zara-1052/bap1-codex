# 65_histones/02_crossmark/section_65m2_coordinate_consequences.R
# Which effects and calls depend on a boundary convention?
# Unit    One matched model under a change of peak start, quiet-bin end or both.
# Inputs  All 65j2–4 fitted panels, laboratory and BED versions.
# Outputs 65_histones/02_crossmark/tables/model_changes.tsv and
#         decision_changes.tsv.gz, including every changed sign and call.
# From research/R in R_env run
# Rscript 65_histones/02_crossmark/section_65m2_coordinate_consequences.R

source("65_histones/02_crossmark/mark_models.R")
folder <- "65_histones/02_crossmark/tables"
panels <- read.delim(file.path(folder,"panels.tsv"))

# 1. Test a single matched contrast. A no-call and a filtered test
# both receive zero for the directional comparison. Also count the
# changes in the set of missing adjusted p-values independently.
compare_models <- function(old,new,ids) {
  first <- calls(old)
  second <- calls(new)
  missing <- function(fit) {
    if (fit$engine=="edgeR") return(is.na(fit$values$FDR))
    is.na(fit$values$padj)
  }
  flag <- function(d) as.integer(d$up)-as.integer(d$down)
  call1 <- flag(first)
  call2 <- flag(second)
  flip <- sign(first$logFC)!=sign(second$logFC)
  q_changed <- missing(old)!=missing(new)
  changed <- call1!=call2
  diff <- abs(first$logFC-second$logFC)
  support <- flip | q_changed | changed
  records <- data.frame(peak_id=ids[support],old_fold=first$logFC[support],new_fold=second$logFC[support],
         old_q=first$FDR[support],new_q=second$FDR[support],old_call=call1[support],new_call=call2[support],
         sign_changed=flip[support],filtered_changed=q_changed[support])
  summary <- data.frame(n=length(ids),old_up=sum(first$up),new_up=sum(second$up),
    old_down=sum(first$down),new_down=sum(second$down),
    old_median=median(first$logFC),new_median=median(second$logFC),
    old_offset=old$offset,new_offset=new$offset,changed_calls=sum(changed),
    lost=sum(changed & call2==0),gained=sum(changed & call1==0),
    reversed=sum(call1*call2<0),sign_changed=sum(flip),changed_filter=sum(q_changed),
    largest_abs_fold=max(diff),peak_of_max=ids[which.max(diff)],
    largest_abs_q=max(abs(first$FDR-second$FDR)))
  list(summary=summary,records=records)
}

# 2. Hold the laboratory-tested peak set fixed. A change to the quiet
# reference can act independently from the BED start. Compare the
# historical fit with each isolated change and then the joint change.
paired_tests <- function(name,quality,stage) {
  path <- function(edge) file.path(folder,"models",paste(edge,quality,sep="_"),name)
  old <- readRDS(file.path(path("lab"),paste0(stage,".rds")))
  new <- readRDS(file.path(path("bed"),paste0(stage,".rds")))
  lab <- readRDS(file.path(path("lab"),"input.rds"))
  bed <- readRDS(file.path(path("bed"),"input.rds"))
  stopifnot(identical(lab$lab$peak_id,bed$lab$peak_id),identical(names(old),names(new)))
  ids <- lab$lab$peak_id
  pair <- function(a,b,arm,change) {
    difference <- compare_models(a,b,ids)
    tag <- data.frame(name,quality,stage,arm,change)
    records <- difference$records
    list(summary=cbind(tag,difference$summary),
         records=cbind(tag[rep(1L,nrow(records)),],records))
  }
  contrasts <- list()
  for (arm in names(old)) {
    if (grepl("_quiet_bed_",arm,fixed=TRUE)) next
    contrasts[[length(contrasts)+1L]] <- pair(old[[arm]],new[[arm]],arm,"peak")
    if (grepl("_quiet_",arm,fixed=TRUE)) {
      corrected <- sub("_quiet_","_quiet_bed_",arm,fixed=TRUE)
      contrasts[[length(contrasts)+1L]] <- pair(old[[arm]],old[[corrected]],arm,"quiet")
      contrasts[[length(contrasts)+1L]] <- pair(old[[arm]],new[[corrected]],arm,"both")
    }
  }
  list(summary=do.call(rbind,lapply(contrasts,"[[","summary")),
       records=do.call(rbind,lapply(contrasts,"[[","records")))
}

# 3. Repeat only models that existed for each quality and panel.
# The bulk depth baselines duplicate four Q15 factorial runs by design.
results <- list()
for (name in panels$analysis) {
  for (quality in c("q15","q0")) {
    results[[length(results)+1L]] <- paired_tests(name,quality,"factorial")
    if (name %in% panels$analysis[1:2]) {
      results[[length(results)+1L]] <- paired_tests(name,quality,"specificity_filtered")
      results[[length(results)+1L]] <- paired_tests(name,quality,"specificity_unfiltered")
    }
  }
  results[[length(results)+1L]] <- paired_tests(name,"q15","bulk")
}
differences <- do.call(rbind,lapply(results,"[[","summary"))
decisions <- do.call(rbind,lapply(results,"[[","records"))
print(aggregate(cbind(changed_calls,reversed,sign_changed,changed_filter)~stage+change,differences,sum))
print(subset(differences,stage=="factorial" & arm=="D_full_g",
    c(name,quality,old_up,new_up,old_down,new_down,changed_calls)))
write_precise(differences,file.path(folder,"model_changes.tsv"))
write_precise(decisions,file.path(folder,"decision_changes.tsv.gz"))
cat("Saved",nrow(differences),"paired models and",nrow(decisions),"affected observations in",folder,"\n")
