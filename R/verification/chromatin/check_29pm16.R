source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
reference <- "../reviews/opus_audit/parmar_method/results"
out <- "29_parmar_method/tables"
verify <- file.path(dirname(reference),"verify/results")
library(limma)
# Refit the extra worksheet sensitivities with an intercept parameter.
# Keep the independent script's whole-model limma table in original
# genomic order. Only the slope appears in the differential results.
scale <- new("normalizers.tsv")
normalizers <- scale$depth_factor
group <- as.integer(scale$genotype=="mut")
design <- model.matrix(~group)
refit <- function(x) {
  y <- log2(x)
  y[!is.finite(y)] <- NA_real_
  fit <- eBayes(lmFit(y,design))
  # The direct slope and contrast are algebraically identical.
  adj <- p.adjust(fit$p.value[,2],"BH")
  ratio <- log2(rowMeans(x[,7:12])/rowMeans(x[,1:6]))
  decision <- rep("no call",length(adj))
  decision[is.na(adj)] <- "untested"
  decision[adj<.05 & ratio<0] <- "down"
  decision[adj<.05 & ratio>0] <- "up"
  data.table(region=rownames(x),ratio=ratio,q=adj,decision=decision,
            strong=!is.na(adj) & adj<.05 & abs(ratio)>=log2(1.5))
}
tallies <- new("fits/tally_effect.tsv")
changes <- new("fits/tally_changes.tsv.gz")
versions <- readRDS(file.path(out,"format_variants.rds"))
eligible <- new("eligibility.tsv.gz")
comparisons <- models <- list()
for (k in seq_len(nrow(tallies))) {
  row_info <- tallies[k]
  name <- row_info$variant
  selected <- which(eligible$keep & eligible$set==row_info$panel)
  coord <- eligible[selected]
  x <- versions[[name]][selected,]
  rownames(x) <- make.unique(paste0(coord$chrom,":",coord$start,"-",coord$end))
  if (row_info$scale=="depth") x <- t(t(x)*normalizers)
  if (name=="scaled") models <- list()
  actual <- refit(x)
  models[[name]] <- actual
  baseline <- if (grepl("^text_.+overlap$",name)) "text" else if (name=="compressed_overlap") "compressed" else "scaled"
  prior <- models[[baseline]]
  stopifnot(sum(actual$decision=="down")==row_info$down,sum(actual$decision=="up")==row_info$up,
     sum(prior$decision=="down")==row_info$corrected_down,sum(prior$decision=="up")==row_info$corrected_up)
  which_changed <- actual$decision!=prior$decision | actual$strong!=prior$strong
  y <- data.table(region=actual$region,variant=name,panel=row_info$panel,scale=row_info$scale,
     historical=actual$decision,corrected=prior$decision,historical_strong=actual$strong,
     corrected_strong=prior$strong,ratio_before=actual$ratio,ratio_after=prior$ratio,
     q_before=actual$q,q_after=prior$q)
  comparisons[[k]] <- y[which_changed]
}
compare_tables("29pm13_membership",rbindlist(comparisons),changes,c("panel","scale","variant","region"),
    c("ratio_before","ratio_after","q_before","q_after"),2e-9,1e-10,
    thresholds=list(q_before=.05,q_after=.05,ratio_before=c(0,log2(1.5),-log2(1.5)),ratio_after=c(0,log2(1.5),-log2(1.5))))
# Independently check all plot coordinates and pointwise decisions.
axes <- new("fits/plot_calls.tsv")
bands <- new("fits/plot_intervals.tsv")
conditional <- new("fits/conditional.tsv")
for (panel_name in c("me3late","pcgenes")) {
  reference_grid <- old(paste0(panel_name,"_global_ratio_sweep.tsv"))
  abscissa <- dcast(axes[regions==panel_name],c_log2_mut_total_vs_depth~direction,value.var="calls")
  stopifnot(all(abscissa$Decrease==reference_grid$down_adjP05),all(abscissa$Increase==reference_grid$up_adjP05),
      max(abs(abscissa$c_log2_mut_total_vs_depth-reference_grid$c_log2_mut_total_vs_depth))<1e-14)
  band <- bands[regions==panel_name]
  changed <- which(diff(sign(abscissa$Decrease-abscissa$Increase))!=0)
  stopifnot(length(changed)==1L,abs(band$last_more_down-abscissa$c_log2_mut_total_vs_depth[changed])<1e-14,
      abs(band$first_more_up-abscissa$c_log2_mut_total_vs_depth[changed+1L])<1e-14)
  check <- conditional[regions==panel_name]
  x <- readRDS(file.path(out,paste0("fits/",panel_name,".rds")))$inputs[[2]]
  for (k in seq_len(nrow(check))) {
    p <- refit(t(t(x)*2^(group*check$log2_shift[k])))
    stopifnot(sum(p$decision=="down")==check$down_adjP05[k],sum(p$decision=="up")==check$up_adjP05[k],
        abs(median(p$ratio,na.rm=TRUE)-check$median_FC_ratio_of_means[k])<1e-12)
  }
}
cat("All",nrow(changes),"changed direction, significance or threshold records, 84 plotted points and eight conditional fits checked\n")
