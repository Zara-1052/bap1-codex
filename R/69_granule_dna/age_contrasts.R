# 69_granule_dna/age_contrasts.R
# Match the same endpoint and chromosome omissions before taking any
# difference. A result enters the pooled table only with four screens.
source("69_granule_dna/screen_comparisons.R")
contrast_fields <- c("mode","coverage","method","group","assay","endpoint","stage")
omission_fields <- c("full",autosomes)
contrast_key <- function(x,fields) do.call(paste,c(x[fields],sep="\t"))

group_change <- function(estimates,left,right) {
  key <- c(setdiff(contrast_fields,"group"),"split")
  a <- estimates[estimates$group==left,]
  b <- estimates[estimates$group==right,]
  i <- match(contrast_key(a,key),contrast_key(b,key))
  keep <- !is.na(i)
  difference <- a[keep,]
  difference$group <- rep(paste(left,right,sep="_minus_"),sum(keep))
  difference[omission_fields] <- a[keep,omission_fields]-b[i[keep],omission_fields]
  difference
}

pooled_screen_changes <- function(estimates) {
  names <- contrast_key(estimates,contrast_fields)
  unique_names <- unique(names)
  stopifnot(!anyDuplicated(estimates[c(contrast_fields,"split")]))
  hits <- vapply(granule_screens,function(s) {
    selected <- which(estimates$split==s)
    selected[match(unique_names,names[selected])]
  },integer(length(unique_names)))
  # A contrast can have adequate coverage in only some choices of
  # discovery samples. Preserve those estimates outside this summary.
  keep <- complete.cases(hits)
  matched <- hits[keep,,drop=FALSE]
  aligned <- lapply(seq_len(ncol(matched)),function(s)
    t(as.matrix(estimates[matched[,s],omission_fields,drop=FALSE])))
  mean <- Reduce("+",aligned)/4
  colnames(mean) <- unique_names[keep]
  int <- genomic_interval(mean)
  central <- lapply(aligned,function(x) x[1,])
  data.frame(estimates[matched[,1],contrast_fields],int[c("value","lo","hi")],
             minimum=do.call(pmin,central),maximum=do.call(pmax,central),row.names=NULL)
}

# Analyze a single choice of technical filter. The chromosome models
# retained here let a reader inspect changes in X'X as well as in Y.
granule_comparison <- function(sites,measure,phase,mode) {
  plans <- chemistry_comparisons(phase,mode)
  results <- list()
  for (split in granule_screens) {
    sets <- granule_populations(sites$masks,split)
    if (mode!="main") sets <- sets[c("gain","loss","gain_KR","gain_Aclow")]
    for (group in names(sets)) {
      base <- data.frame(group,split,mode)
      results[[length(results)+1L]] <- compare_group(sites,measure,sets[[group]],base,plans)
    }
  }
  eligibility <- dplyr::bind_rows(lapply(results,"[[","coverage"))
  rows <- dplyr::bind_rows(lapply(results,"[[","values"))
  estimates <- rbind(rows,group_change(rows,"gain","loss"),
                     group_change(rows,"gain_KR","gain_Aclow"))
  models <- unlist(lapply(results,"[[","moments"),recursive=FALSE,use.names=FALSE)
  supported <- eligibility$method=="score" & eligibility$lowest>=eligibility$minimum
  stopifnot(length(models)==sum(supported))
  list(summary=pooled_screen_changes(estimates),coverage=eligibility,
       screens=data.frame(rows[c("group","split","mode","coverage","method","assay","endpoint","stage")],
                          estimate=rows$full),
       estimates=estimates,models=simplify2array(models))
}

# Preserve the full deletion vectors separately from the compact tables.
# The rows of the model array follow passing score rows of the coverage file.
save_granule_comparison <- function(results,phase,mode,out) {
  folder <- file.path(out,phase)
  dir.create(folder,showWarnings=FALSE,recursive=TRUE)
  stem <- file.path(folder,mode)
  write_precise(results$summary,paste0(stem,".tsv.gz"))
  write_precise(results$coverage,paste0(stem,"_coverage.tsv.gz"))
  write_precise(results$screens,paste0(stem,"_screens.tsv.gz"))
  saveRDS(results[c("estimates","models")],paste0(stem,"_deletions.rds"))
  cat(phase,mode,nrow(results$summary),"summaries from",nrow(results$coverage),
      "eligibility decisions and",dim(results$models)[4],"fits\n")
}
