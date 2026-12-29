# 65_gst_runs/section_65gb04_adult_omissions.R
# Is the August comparison unusually sensitive to the unfiltered S48 BAM?
# Unit    A full-width adult GST interval in the original normalized-count export.
# Inputs  65ga03 integers, 65ga06–07 column identities and August release.
# Outputs 65_gst_runs/tables/aug_fits/*.rds, aug_s48_sensitivity.tsv,
#         aug_models.tsv, aug_drop_one.tsv and s48_normalization.tsv.
# From research/R on EC2 in diffbind run
# Rscript 65_gst_runs/section_65gb04_adult_omissions.R

suppressPackageStartupMessages(library(DESeq2))
source("65_gst_runs/input_tables.R")
source("65_gst_runs/negative_binomial.R")
folder <- file.path(run_tables,"aug_fits")
dir.create(folder,showWarnings=FALSE,recursive=TRUE)
aug <- read.csv(table_file("aug",TRUE),row.names=1,check.names=FALSE)
release <- read_results("aug")
raw <- read_gst("raw_aug.rds")$raw
sheet <- subset(read_gst("export_columns.tsv"),table=="aug")
columns <- sheet$column
stopifnot(identical(colnames(raw),columns),identical(names(aug)[-(1:5)],columns))
observed <- as.matrix(aug[columns])
j <- match(peak_key(aug),peak_key(release))
stopifnot(!anyNA(j),!anyDuplicated(j),length(j)==nrow(release))
lab <- release[j,]
call <- ifelse(lab$FDR<threshold,sign(lab$Fold),0)
meta <- data.frame(row.names=columns,cond=factor(sheet$genotype,levels=c("ctrl","mut")),
                   run=factor(sheet$run))
omit <- columns!="S48mut1"
print(meta)

# 1. Three August columns contain no single-count row. Adjacent
# spacings and the independently inferred integer multiplier both
# recover the same raw matrix. Preserve each numerical definition.
min_step <- apply(observed,2,function(v) min(diff(sort(unique(c(0,v))))))
integral <- vapply(aug[columns],function(v) {
  for (k in 1:3) {
    step <- min(v[v>0])/k
    if (max(abs(v/step-round(v/step)))<1e-6) return(step)
  }
  stop("No integer reconstruction")
},0)
stopifnot(all(round(sweep(observed,2,min_step,"/"))==raw),
          all(round(sweep(observed,2,integral,"/"))==raw))
base_size <- 1/min_step
verifier_size <- 1/integral
all <- rep(TRUE,length(columns))

# 2. In both analyses a positive sign means higher signal in mutants.
# The original dropped-column model recenters the remaining factors.
# The second analysis leaves them on the original scale and uses DESeq().
fit_subset <- function(id,keep,design,factors,driver,filtered=TRUE) {
  d <- gst_wald(raw[,keep],droplevels(meta[keep,]),design,c("cond","mut","ctrl"),
                factors,driver=driver,independent=filtered)
  saveRDS(d,file.path(folder,paste0(id,".rds")))
  hit <- d$counts$call
  cat(id,sum(hit!=0),"calls,",sum(hit!=call),"labels different from all-library export\n")
  hit
}
center <- function(x) x/mean(x)
primary <- fit_subset("primary",all,~cond,center(base_size),"wald")
without <- fit_subset("without",omit,~cond,center(base_size[omit]),"wald")
report <- function(label,hit) data.frame(model=label,calls=sum(hit!=0),up=sum(hit>0),
      down=sum(hit<0),lab_calls_retained_same_sign=sum(hit==call & call!=0),
      lab_calls=sum(call!=0),opposite_sign_calls=sum(hit*call<0),lab_up=sum(call==1),lab_down=sum(call== -1))
first <- rbind(report("Aug refit, 14 libraries",primary),
               report("Aug refit, without S48mut1 (7 ctrl v 6 mut)",without))
print(first)
write_precise(first,file.path(run_tables,"aug_s48_sensitivity.tsv"))

# 3. Check which settings recover the archived call labels before
# applying the verifier's first exact setting to all leave-one fits.
plain <- fit_subset("plain",all,~cond,verifier_size,"DESeq")
no_filter <- fit_subset("no_filter",all,~cond,verifier_size,"DESeq",FALSE)
by_date <- fit_subset("by_date",all,~run+cond,verifier_size,"DESeq")
summary <- rbind(report("condition and filtering",plain),
           report("condition only, no filtering",no_filter),
           report("date and condition",by_date))
summary$mismatches <- c(sum(plain!=call),sum(no_filter!=call),sum(by_date!=call))
print(summary)
stopifnot(all(plain==call))
write_precise(summary,file.path(run_tables,"aug_models.tsv"))
deletions <- list()
for (column in columns) {
  use <- columns!=column
  hit <- fit_subset(paste0("drop_",column),use,~cond,verifier_size[use],"DESeq")
  retained <- sum(hit!=0 & hit==plain)
  deletions[[column]] <- data.frame(dropped=column,calls=sum(hit!=0),up=sum(hit>0),
    down=sum(hit<0),retained_same_sign=retained,reversed=sum(hit*plain<0),
    frac_retained=retained/sum(plain!=0))
  if (column=="S48mut1") s48 <- hit
  invisible(gc())
}
results <- do.call(rbind,deletions)
print(results)
write_precise(results,file.path(run_tables,"aug_drop_one.tsv"))

# 4. Address the two different S48 estimates one decision at a time.
# Change the recovered step, then the size-factor centering, then the
# fitting driver. Keep regional changes available for inspection.
step_only <- fit_subset("integer_step",omit,~cond,center(verifier_size[omit]),"wald")
uncentered <- fit_subset("uncentered",omit,~cond,verifier_size[omit],"wald")
trace <- data.frame(aug[key],reported=call,spacing_centered=without,
      integer_centered=step_only,integer_original=uncentered,verifier=s48)
steps <- trace[trace$spacing_centered!=trace$integer_centered |
               trace$integer_centered!=trace$integer_original |
               trace$integer_original!=trace$verifier,]
print(head(steps))
write_precise(steps,file.path(run_tables,"s48_normalization.tsv"))
cat("Saved 21 full GST fits and",nrow(steps),"sensitive intervals in",run_tables,"\n")
print(sessionInfo())
