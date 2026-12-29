# verification/rna/check_97r03_05.R
# Rscript verification/rna/check_97r03_05.R from research/R in mariner_env
# Compare original full-resolution input rows and displayed labels separately.
# Motif TSVs use %.9g. Allow half of their last place plus 1e-12 absolute.
source("shared/formats.R")
source("shared/precision.R")
out <- "97_rna_discussion/tables"
prior <- "../investigations/noncg/results"
sources <- "66_noncg"
read <- function(file) read.delim(file.path(out,file),check.names=FALSE)
old <- function(file) read.delim(file.path(prior,file),check.names=FALSE)
check <- function(test,x,y,abs_tol=0,rel_tol=0) {
  stopifnot(length(x)==length(y),all(is.na(x)==is.na(y)))
  delta <- abs(x-y)
  failures <- which(delta>abs_tol+rel_tol*abs(y))
  if (length(failures)) {
    i <- failures[1]
    stop(test," at ",i," observed ",x[i]," expected ",y[i])
  }
  data.frame(test,cells=length(x),different=sum(delta>0,na.rm=TRUE),missing=sum(is.na(x)),
             maximum=max(delta,na.rm=TRUE),worst=which.max(delta),abs_tol,rel_tol)
}
record <- list()
curves <- read("cac_observations.tsv.gz")
raw <- read_parquet(file.path(prior,"GST401_inputs.parquet"))
refs <- as.data.frame(readRDS(file.path(sources,"tables/plot_readout.rds"))$curves)
i <- match(curves$row,raw$row)
stopifnot(!anyNA(i),!anyDuplicated(i),setequal(i,which(is.finite(raw$CAC_delta))))
fields <- c("chr","start","end","row","group")
stopifnot(all(curves[fields]==raw[i,fields]),all(curves[fields]==refs[fields]),
          all(curves$sites==raw$CAC_n[i]))
record$delta <- check("CAC changes",curves$delta,raw$CAC_delta[i],1e-12,1e-12)
record$ecdf <- check("all plotted cumulative fractions",curves$cumulative,refs$fraction,1e-15)
record$width <- check("displayed widths",curves$width,raw$end[i]-raw$start[i])
counts <- read("cac_directions.tsv")
old_counts <- subset(old("combined_prevalence.tsv"),threshold_pp==0 & context=="CAC" & subset %in% c("noncre","noCG"))
key <- function(d) paste(d$subset,d$group)
j <- match(key(counts),key(old_counts))
columns <- c("n_input","n_with_sites","n_increase","n_decrease","n_within")
stopifnot(!anyNA(j),!anyDuplicated(j),nrow(counts)==nrow(old_counts))
record$counts <- check("all sign counts",as.matrix(counts[columns]),as.matrix(old_counts[j,columns]))
for (name in c("up","invariant","down")) {
  data <- raw[raw$group==name & is.finite(raw$CAC_delta),]
  visible <- curves[curves$group==name,]
  stopifnot(all(visible$within_axis==(visible$delta>= -19 & visible$delta<=36)),
            sum(visible$delta>0)==sum(data$CAC_delta>0),sum(visible$delta<0)==sum(data$CAC_delta<0))
}

# Recheck the exact samples and test chromosomes, training coefficients
# and squared errors against the larger 66l6 run of nine models.
input <- readRDS(file.path(sources,"predictions/GST401_sets.rds"))
fits <- readRDS(file.path(out,"gst_predictions.rds"))
all_rows <- read("gst_eligibility.tsv.gz")
stopifnot(all(all_rows$row[all_rows$used]==input$included),all(all_rows$row[!all_rows$used]==input$excluded))
scores <- read("gst_model_scores.tsv")
expected <- subset(old("GST401_sensitivity.tsv"),outcome=="Fold")
idx <- match(paste(scores$population,scores$model),paste(expected$subgroup,expected$model))
stopifnot(!anyNA(idx),!anyDuplicated(idx),all(scores$n==expected$n[idx]))
record$R2 <- check("held-out R2",scores$R2,expected$R2[idx],1e-9)
record$rmse <- check("held-out RMSE",scores$rmse,expected$rmse[idx],1e-9)
changes <- read("gst_score_change.tsv")
gains <- subset(old("GST401_sensitivity_gain.tsv"),outcome=="Fold" & smaller=="new" & larger=="new_CAC")
gain <- gains[match(changes$population,gains$subgroup),]
record$gain <- check("R2 gain",changes$increase,gain$R2_gain,1e-9)
record$mse <- check("relative MSE gain",changes$relative_mse_gain,gain$relative_mse_gain,1e-9)
for (population in names(fits)) {
  fit <- fits[[population]]
  key <- as.data.frame(fit$keys)
  base <- input$fits[[paste("Fold",population)]]
  j <- match(key$row,raw$row)
  stopifnot(identical(base$id,key$row),all(key[c("chr","start","end")]==raw[j,c("chr","start","end")]),
            all(fit$observed==raw$Fold[j]))
  chrom <- as.integer(sub("^chr","",key$chr))
  stopifnot(all(key$fold5==(chrom-1L)%%5L),all(tabulate(chrom,19L)==base$n))
  for (name in names(fit$predicted)) {
    for (k in 1:5) {
      from <- fit$training[[k]]
      to <- base$models[[k]]
      stopifnot(identical(from$test_chromosomes,to$test_chromosomes),
                setequal(unique(chrom[key$fold5==k-1L]),to$test_chromosomes),
                identical(from$columns,to$columns),identical(names(from$fits[[name]]$beta),input$models[[name]]),
                from$fits[[name]]$rank==to$fits[[name]]$rank)
      a <- c(from$mean,from$sd,from$response_mean,from$fits[[name]]$beta)
      b <- c(to$mean,to$sd,to$response_mean,to$fits[[name]]$beta)
      record[[paste(population,name,k)]] <- check(paste(population,name,"fold",k),a,b,1e-9,1e-9)
    }
    errors <- as.vector(rowsum((fit$predicted[[name]]-fit$observed)^2,chrom))
    record[[paste(population,name)]] <- check(paste(population,name,"SSE"),errors,base$errors[[name]],1e-9,1e-9)
  }
}
# Reconcile all selected tile IDs and motif counts, then each library
# ratio and the two independent within-batch exchange tests.
segments <- read("neighbor_segments.tsv.gz")
original <- read_parquet(file.path(prior,"motif_matched_pairs.parquet"))
chosen <- original[original$subset=="main" & original$emseq_CAother!=0,]
k <- match(paste(segments$chr,segments$row),paste(chosen$chr,chosen$row))
stopifnot(!anyNA(k),!anyDuplicated(k),nrow(chosen)==nrow(segments))
for (field in names(chosen)) stopifnot(all(segments[[field]]==chosen[[field]][k]))
record$segments <- check("all matched starts",segments$CAC_start,chosen$CAC_start[k])
signal <- read("neighbor_libraries.tsv")
published <- subset(old("motif_matched_libraries.tsv.gz"),subset=="main" & selector=="emseq_CAother" &
                    mark=="gst" & stage=="adult" & role=="primary")
for (level in c("high","low","difference")) {
  x <- published[published$level==level,]
  j <- match(signal$track,x$track)
  stopifnot(!anyNA(j),!anyDuplicated(j),all(signal$batch==x$batch[j]),all(signal$condition==x$condition[j]))
  record[[level]] <- check(paste("library",level),signal[[level]],x$log2ratio[j],1e-12,5.01e-9)
}
contrasts <- read("neighbor_shifts.tsv")
reference <- subset(old("motif_matched_contrasts.tsv"),subset=="main" & selector=="emseq_CAother" &
                      stage=="adult" & mark=="gst" & batch=="primary")
i <- match(contrasts$level,reference$level)
stopifnot(!anyNA(i),all(contrasts$n_batch_perm==reference$n_batch_perm[i]),
          all(contrasts$n_pair_perm==reference$n_pair_perm[i]))
fields <- c("diff_log2ratio","se","ci95_low","ci95_high","two_sided_batch_permutation","two_sided_pair_swap")
record$motif <- check("motif contrasts",as.matrix(contrasts[fields]),as.matrix(reference[i,fields]),1e-12,5.01e-9)
record$percent <- check("relative GST percent",contrasts$change_percent,
                        100*expm1(log(2)*reference$diff_log2ratio[i]),1e-7)
proof <- do.call(rbind,record)
print(tail(proof,9))
write_precise(proof,"verification/rna/97r03_05.tsv")
