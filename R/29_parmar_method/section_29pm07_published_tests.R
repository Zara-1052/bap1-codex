# 29_parmar_method/section_29pm07_published_tests.R
# Which statistical analysis predicts the calls reported in Figure 3D?
# Unit    one late H3K27me3 peak measured in four early and four late samples
# Inputs  29pm06 submitted 3B late, 3D and S5B worksheets
# Outputs candidate designs, inputs, effects, individual decisions and residuals
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm07_published_tests.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_parmar_method/tables"
source("29_parmar_method/moderated_effects.R")
dest <- file.path(out,"S3")
sheets <- readRDS(file.path(dest,"submitted.rds"))
figure <- sheets$figure
values <- sheets$late
stopifnot(identical(values$Coordinate,figure$Coordinate))
x <- as.matrix(values[,-1L])
rownames(x) <- values$Coordinate
age <- factor(ifelse(grepl("late",colnames(x)),"late","early"),levels=c("early","late"))
design <- model.matrix(~0+age)
colnames(design) <- levels(age)
rownames(design) <- colnames(x)
contrast <- limma::makeContrasts(late-early,levels=design)
cutoff <- .05

# 29pm07.1  Try log2 of each measurement without rescaling libraries ----
# Nonfinite values on the log scale are missing within that region.
# The model estimates a late-minus-early effect and shares information
# about variance across all observed regions before the BH adjustment.
log2_values <- log_signal(x)
print(design)
print(contrast)
print(x[rowSums(x==0)>0,,drop=FALSE])
base_fit <- moderated_effect(log2_values,design,contrast)
print(cbind(Coordinate=figure$Coordinate[1:3],base_fit[1:3],published=figure$adj.P.Val[1:3]))
cat("Calls predicted and observed at adjusted P < 0.05",
    sum(base_fit$adj.P.Val<cutoff),sum(figure$adj.P.Val<cutoff),"\n")

# 29pm07.2  Would normalization or a variance trend explain the same calls? ----
# Each entry measures continuous coverage summed across scaled bins.
# Treating it as a count matrix here tests distinct historical models.
raw <- edgeR::DGEList(counts=x)
trimmed <- edgeR::calcNormFactors(raw,method="TMM")
inputs <- list(log=log2_values,plus_one=log2(x+1),
         cpm=edgeR::cpm(raw,log=TRUE),tmm=edgeR::cpm(trimmed,log=TRUE))
samples <- data.table(id=colnames(x),age=as.character(age),column_sum=colSums(x),
                 tmm=trimmed$samples$norm.factors)
print(samples)
write_precise(samples,file.path(dest,"age_libraries.tsv"))
fits <- list()
labels <- c(log="log2(x), zeros NA",plus_one="log2(x+1)",cpm="cpm log, libsize",tmm="cpm log, TMM")
for (name in names(inputs)) {
  title <- labels[[name]]
  fits[[title]] <- if (name=="log") base_fit else moderated_effect(inputs[[name]],design,contrast)
  fits[[paste0(title,", trend")]] <- moderated_effect(inputs[[name]],design,contrast,trend=TRUE)
}
for (method in c("libsize","TMM")) {
  title <- paste("voom",method)
  transformed <- limma::voom(if (method=="TMM") trimmed else raw,design)
  inputs[[title]] <- list(E=transformed$E,weights=transformed$weights)
  fits[[title]] <- moderated_effect(transformed,design,contrast)
}
saveRDS(list(design=design,contrast=contrast,values=inputs),file.path(dest,"age_inputs.rds"))
both <- rbindlist(fits,idcol="candidate")
both[,Coordinate:=figure$Coordinate,by=candidate]
both[,published:=figure$adj.P.Val,by=candidate]
both[,reported_fc:=figure[["log2 FC"]],by=candidate]
both[,decision:=adj.P.Val<cutoff]
both[,matches:=(decision==(published<cutoff))]
comparison <- both[is.finite(adj.P.Val) & is.finite(published),
  .(n=.N,max_abs_adjP_diff=max(abs(adj.P.Val-published)),
    cor_log10_adjP=cor(log10(adj.P.Val),log10(published)),calls_agree_0.05=mean(matches),
    n_sig_candidate=sum(decision),n_sig_published=sum(published<cutoff),
    max_abs_logFC_vs_pub=max(abs(logFC-reported_fc)),median_abs=median(abs(adj.P.Val-published))),
  by=candidate]
print(comparison)
write_precise(both,file.path(dest,"candidate_decisions.tsv.gz"))
write_precise(comparison,file.path(dest,"candidate_summary.tsv"))

# 29pm07.3  Are the six zeros responsible for the residual difference? ----
# Dropping entire rows changes the multiple-testing family. Keeping
# negative infinity instead of NA is a separate sensitivity.
positive <- rowSums(x<=0)==0
drop_zero <- moderated_effect(log2(x[positive,]),design,contrast)
with_infinity <- moderated_effect(log2(x),design,contrast)
checks <- data.table(Coordinate=figure$Coordinate,positive=positive,published=figure$adj.P.Val,
              fitted=base_fit$adj.P.Val,with_infinity=with_infinity$adj.P.Val)
checks[positive==TRUE,dropped_zero:=drop_zero$adj.P.Val]
checks[,absolute:=abs(fitted-published)]
print(checks[,.(n=.N,max_error=max(absolute),above=sum(absolute>1e-6)),by=positive])
print(quantile(checks$absolute,c(.50,.90,.99,1)))
print(checks[positive==TRUE & ((dropped_zero<cutoff)!=(published<cutoff))])

# 29pm07.4  Could 19 extra tests account for the difference? ----
# Their raw probabilities and measurements are unavailable. p=1 and
# the reported adjusted P are historical large-p approximations.
# Only p=0 and the reported adjusted P bound the unknown raw value
# under BH. Even that calculation holds the fitted priors fixed.
extra <- sheets$supplement[!Coordinate %in% figure$Coordinate]
extra_p <- list(all_large=rep(1,nrow(extra)),upper=extra$adj.P.Val,lower=rep(0,nrow(extra)))
for (field in names(extra_p)) {
  p <- p.adjust(c(base_fit$P.Value,extra_p[[field]]),"BH")
  checks[,(field):=p[seq_len(.N)]]
}
checks[,outside_fixed_bounds:=published<lower | published>upper]
print(checks[,.(outside=sum(outside_fixed_bounds),below=sum(published<lower),above=sum(published>upper))])
print(checks[,lapply(.SD,function(z)max(abs(z-published),na.rm=TRUE)),
   .SDcols=c("fitted","with_infinity","dropped_zero","all_large","lower","upper")])
write_precise(checks,file.path(dest,"zero_and_family.tsv.gz"))
cat("Saved age-model inputs and decisions in",dest,"\n")
sessionInfo()
