# 65_gst_scale/section_65gs17_uniform_shift.R
# How far would all genotype effects have to shift to balance GST gains and losses?
# Unit    A fixed standard error at each window and one common log2 offset.
# Inputs  65gs08 exposure-specific fits, 65gs16 gene labels and February laboratory results.
# Outputs 65_gst_scale/tables/ shift_grid.tsv.gz, sec75_tipping.tsv, lab_shift_grid.tsv,
#         reconstructed_errors.rds, tipping_exclusions.tsv and shift_zero_differences.tsv.gz.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_scale/section_65gs17_uniform_shift.R

source("65_gst_scale/signal_grid.R")
source("65_gst_runs/fragment_sets.R")
model <- read_scale("weighted_gene_inputs.rds")
offsets <- seq(-60L,0L)/100
pd <- reticulate::import("pandas",convert=FALSE)

# 1. Hold each SE fixed. Recompute a two-sided normal tail and
# one BH family per shift. This approximation does not re-estimate
# dispersion, remove outliers or repeat independent filtering.
shifted_calls <- function(fold,se,delta) {
  z <- (fold+delta)/se
  p <- 2*pnorm(-abs(z))
  q <- p.adjust(p,"BH")
  ifelse(q<threshold,sign(z),0)
}
shift_grid <- function(fold,se,values) {
  stopifnot(all(is.finite(fold)),all(is.finite(se)),all(se>0))
  counts <- t(vapply(values,function(delta) {
    call <- shifted_calls(fold,se,delta)
    c(UP=sum(call>0),DOWN=sum(call<0))
  },c(UP=0,DOWN=0)))
  data.frame(delta=values,counts)
}

# 2. The first grid starts at the fitted estimate and steps down
# by 0.01 log2. Locate the first point where gains no longer
# outnumber losses. Separately find the shift that would move
# the median gene value with no significant peaks to zero.
reports <- grid <- dropped <- mismatches <- list()
for (id in sort(names(model$models),method="radix")) {
  genes <- model$models[[id]]
  median_shift <- -median(genes$fold[genes$eligible & genes$cls=="No significant peaks"])
  x <- read_scale(file.path("models",paste0(id,".rds")))$table
  use <- is.finite(x$log2FC) & is.finite(x$lfcSE) & x$lfcSE>0
  fold <- x$log2FC[use]
  se <- x$lfcSE[use]
  results <- shift_grid(fold,se,offsets)
  grid[[id]] <- data.frame(run=id,results)
  initial <- shifted_calls(fold,se,0)
  calls <- ifelse(x$padj[use]<threshold,sign(fold),0)
  changed <- which(initial!=calls)
  mismatches[[id]] <- data.frame(run=rep(id,length(changed)),peak_id=x$peak_id[use][changed],
      fit=calls[changed],approximation=initial[changed],missing_p=x$missing_p[use][changed],
      missing_q=x$missing_q[use][changed])
  dropped[[id]] <- data.frame(run=id,n=nrow(x),included=sum(use),missing_q=sum(x$missing_q),
              missing_p=sum(x$missing_p),zero_shift_changes=length(changed))
  candidate <- results$delta[results$UP<=results$DOWN]
  balance <- if(length(candidate)) max(candidate) else NA_real_
  display <- function(delta) with(results[results$delta==delta,],sprintf("(%d, %d)",UP,DOWN))
  reports[[id]] <- data.frame(run=id,up_at_0=sum(initial>0),down_at_0=sum(initial<0),
       shift_zeroing_NS_median=median_shift,shift_equalising_up_down=balance,
       up_down_at_minus0p2=display(-.2),up_down_at_minus0p3=display(-.3))
  cat(id,"balance at",balance,"and",length(changed),"call differences at zero shift\n")
}
write_precise(do.call(rbind,grid),file.path(scale_tables,"shift_grid.tsv.gz"))
write_precise(do.call(rbind,dropped),file.path(scale_tables,"tipping_exclusions.tsv"))
write_precise(do.call(rbind,mismatches),file.path(scale_tables,"shift_zero_differences.tsv.gz"))
write_precise(do.call(rbind,reports),file.path(scale_tables,"sec75_tipping.tsv"))

# 3. The independent check uses every chromosome and the reported
# difference of group log concentrations. Invert the original
# two-sided p before dividing the effect by the recovered |z|.
# Use the publication's decimal reader before ranking concentrations.
lab <- reticulate::py_to_r(pd$read_csv(table_file("feb"),sep="\t",quoting=3L,
                   usecols=c(key,"Conc_mut","Conc_ctrl","Fold","p.value","FDR")))
lfc <- lab$Conc_mut-lab$Conc_ctrl
p <- pmax(1e-300,pmin(1,lab$p.value))
z <- qnorm(p/2,lower.tail=FALSE)
valid <- z>1e-6 & abs(lfc)>1e-9
strength <- (lab$Conc_mut+lab$Conc_ctrl)/2
breaks <- unique(quantile(strength,seq(0,1,length.out=51L),names=FALSE))
bin <- cut(strength,breaks,labels=FALSE,include.lowest=TRUE)
se <- rep(NA_real_,length(lfc))
se[valid] <- abs(lfc[valid])/z[valid]
typical <- tapply(se,bin,median,na.rm=TRUE)
se[!valid] <- typical[as.character(bin[!valid])]
cat(sum(!valid),"standard errors imputed from the same concentration stratum\n")
print(head(data.frame(lab[!valid,key],bin=bin[!valid],se=se[!valid])))
saveRDS(data.frame(lab[key],lfc,p,z,valid,strength,bin,se),file.path(scale_tables,"reconstructed_errors.rds"))
independent <- shift_grid(lfc,se,seq(-50L,20L)/100)
closest <- which.min(abs(independent$UP-independent$DOWN))
print(independent[c(which(independent$delta==0),closest),])
write_precise(independent,file.path(scale_tables,"lab_shift_grid.tsv"))
cat("Saved both grids and the approximations' zero-shift checks to",scale_tables,"\n")
