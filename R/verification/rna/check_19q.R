# From research/R   Rscript verification/rna/check_19q.R
# The default and fresh historical analyses must still be byte-identical.
# Reconstruct all early H2A.Zac and H2A.Zub assignments from the fixed
# physical libraries and test the effects with stats::t.test.
source("verification/rna/check_table.R")
source("shared/precision.R")
base <- "19_long_genes/tables"
out <- "19_long_genes/identity"
rescaled <- identical(Sys.getenv("RNA_19_RESCALE"),"1")
if (rescaled) out <- file.path(out,"rescaled")
suffix <- if (rescaled) "19q_rescaled" else "19q"
report_path <- function(what="") file.path("verification/rna",paste0(suffix,what,".tsv"))
repeat_folder <- if (rescaled) "verification/rna/iterations/19_identity_check" else
  "verification/rna/iterations/19_identity"
files <- list.files(repeat_folder)
replay <- data.frame(file=files,bytes=file.size(file.path(repeat_folder,files)),
                     same=unname(tools::md5sum(file.path(repeat_folder,files)))==
                          unname(tools::md5sum(file.path(base,files))))
write_precise(replay,report_path("_replay"))
stopifnot(all(replay$same),nrow(replay)==27L)
alternates <- c(recorded=base,exchange=file.path(out,"exchange"),exclude=file.path(out,"exclude"))
source_tracks <- read.delim("02_chromatin_signals/identity/assignments.tsv")
effects <- read.delim(file.path(out,"gene_effects.tsv.gz"))
panels <- read.delim(file.path(out,"panel_effects.tsv.gz"))
crossed <- read.delim(file.path(out,"age_interactions.tsv.gz"))
within <- read.delim(file.path(out,"within_panel.tsv.gz"))
changes <- differences <- all_tests <- list()
fields <- c("delta","lo","hi","p","n_perm","p_perm")
welch <- function(values,case) {
  fit <- t.test(values[case],values[!case])
  c(delta=mean(values[case])-mean(values[!case]),lo=fit$conf.int[1],hi=fit$conf.int[2],p=fit$p.value)
}
check_labels <- function(data,cases,target,label) {
  stopifnot(nrow(data)==nrow(target))
  reference <- as.data.frame(t(apply(data,1,welch,case=cases)))
  # Reassign controls instead of mutants to test all label combinations.
  controls <- combn(seq_len(ncol(data)),sum(!cases))
  alternative <- apply(controls,2,function(i)
    rowMeans(data[,-i,drop=FALSE])-rowMeans(data[,i,drop=FALSE]))
  reference$n_perm <- ncol(controls)
  reference$p_perm <- rowMeans(abs(alternative)>=abs(reference$delta)-1e-10)
  compare_sheet(target[fields],reference,label,exact=c("n_perm","p_perm"),signed="delta",hits=c("p","p_perm"))
}
keys <- c("early_zac","early_zub")
unaffected <- function(d) {
  use <- d$metric %in% c("zac","zub") & d$age %in% c("early","interaction")
  d[!use,,drop=FALSE]
}
for (tag in c("lab100","lab25")) {
  read_assay <- function(dir,suffix) readRDS(file.path(dir,paste0(tag,"_",suffix,".rds")))
  normal <- read_assay(base,"profiles")
  raw_counts <- cbind(normal$early_zac$x,normal$early_zub$x)
  original_genes <- read_assay(base,"genes_unrounded")
  original_weights <- read_assay(base,"weights_unrounded")
  for (version in names(alternates)) {
    folder <- alternates[[version]]
    fits <- read_assay(folder,"profiles")
    genes <- read_assay(folder,"genes_unrounded")
    weights <- read_assay(folder,"weights_unrounded")
    assays <- setdiff(names(fits),keys)
    unchanged <- setdiff(names(genes),paste0(rep(keys,each=3),c("_mean","_diff","_base")))
    stopifnot(identical(fits[assays],normal[assays]),identical(genes[unchanged],original_genes[unchanged]),
              identical(weights,original_weights))
    # Every downstream control rotation, joint feature, RNA, DNA and
    # forecasting input is in these unchanged fields. No early antibody
    # serves as an eligibility criterion or a balancing predictor.
    for (section in c("contrasts","groups","libraries")) {
      before <- unaffected(read_assay(base,paste0(section,"_unrounded")))
      after <- unaffected(read_assay(folder,paste0(section,"_unrounded")))
      rownames(after) <- rownames(before) <- NULL
      stopifnot(identical(before,after))
    }
    differences[[paste(tag,version)]] <- data.frame(tag=tag,version=version,
      unaltered_fields=length(unchanged),unaltered_assays=length(assays),n_main=sum(genes$main),
      eligible_changed=sum(genes$main!=original_genes$main),weight_values=nrow(weights)*(ncol(weights)-5L))
    if (rescaled && version!="recorded") {
      remeasured <- readRDS(file.path(folder,"intervals_unrounded.rds"))
      stopifnot(identical(genes$gid,remeasured$gid))
    }
    for (mark in c("zac","zub")) {
      ids <- source_tracks$track[which(source_tracks[[version]]==mark)]
      group <- source_tracks$condition[match(ids,source_tracks$track)]=="mut"
      score <- raw_counts[,ids,drop=FALSE]
      fit <- fits[[paste0("early_",mark)]]
      valid <- complete.cases(score)
      if (rescaled && version!="recorded") {
        input <- as.matrix(remeasured[ids])
        input <- matrix(as.numeric(sprintf("%.10g",input)),nrow=nrow(input),dimnames=dimnames(input))
        input[input<=0] <- NA_real_
        score <- log2(input)
        valid <- complete.cases(score)
        stopifnot(max(abs(fit$x[,ids,drop=FALSE]-score),na.rm=TRUE)<1e-12)
      } else {
        stopifnot(identical(fit$x[,ids,drop=FALSE],score),identical(fit$base,normal[[paste0("early_",mark)]]$base))
      }
      stopifnot(identical(unname(fit$valid),unname(valid)),identical(fit$mutant[match(ids,fit$labels)],group))
      if (tag=="lab100") {
        target <- effects[effects$version==version & effects$mark==mark,]
        stopifnot(identical(genes$gid[valid],target$gid))
        all_tests[[paste(version,mark)]] <- check_labels(score[valid,,drop=FALSE],group,target,paste(version,mark,"genes"))
      }
      # Calculate the weighted arm contrast directly from the recorded
      # physical tracks and re-normalized within-arm gene weights.
      use <- panels$tag==tag & panels$version==version & panels$metric==mark
      targets <- panels[use,]
      target_data <- t(vapply(targets$design,function(design) {
        w <- weights[[design]][valid]
        v <- score[valid,,drop=FALSE]
        colSums(v*pmax(w,0))/sum(w[w>0])-colSums(v*pmin(w,0))/sum(w[w<0])
      },numeric(ncol(score))))
      targets$delta <- targets$estimate
      all_tests[[paste(version,mark,tag)]] <- check_labels(target_data,group,targets,paste(version,mark,tag,"designs"))
    }
  }
}
write_precise(do.call(rbind,differences),report_path("_designs"))
for (label in c("early","within","interaction")) {
  d <- switch(label,early=panels,within=within,interaction=crossed)
  if (label=="within") d$design <- d$panel
  d <- d[c("tag","metric","design","version","estimate","lo","hi")]
  before <- d[d$version=="recorded",setdiff(names(d),"version")]
  after <- d[d$version!="recorded",]
  merged <- merge(after,before,by=c("tag","metric","design"),suffixes=c("","_recorded"))
  stopifnot(nrow(merged)==nrow(after))
  merged$sign_change <- with(merged,sign(estimate)!=sign(estimate_recorded))
  merged$interval_change <- with(merged,(lo>0 | hi<0)!=(lo_recorded>0 | hi_recorded<0))
  changes[[label]] <- data.frame(test=label,merged)
}
all_changes <- do.call(rbind,changes)
print(with(all_changes,table(test,version,interval_change)))
write_precise(all_changes,report_path("_changes"))
write_checks(do.call(rbind,all_tests),report_path())
