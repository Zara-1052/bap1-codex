# verification/rna/check_69gd10_11.R
# Rscript verification/rna/check_69gd10_11.R from research/R in mariner_env
# Compare all recorded cells to archive, then all memberships, model inputs
# and chromosome deletions to an independent source replay. The unarchived
# 48M-prefix option has only the replay. No widened tolerances for this route.
source("shared/formats.R")
source("69_granule_dna/measurement_tables.R")
root <- "69_granule_dna"
tables <- file.path(root,"tables")
panels <- file.path(root,"panels")
proof <- "verification/rna"
replay <- Sys.getenv("GRANULE_MODELS_REPLAY",file.path(proof,"iterations/granule/models"))
reference <- "../investigations/granule_dna/results"
sites <- readRDS(file.path(tables,"sites.rds"))
rates <- read.delim(file.path(replay,"measurements.tsv"))
stopifnot(nrow(rates)==33L,!anyDuplicated(rates[c("phase","mode")]))
# Accumulation in the mean cross-products and coefficient solves is
# checked to 1e-9. The paired t interval allows 1e-8, including the
# propagated deletion errors. Raw inputs must match without tolerance.
tolerance <- 1e-9
interval_tolerance <- 1e-8
signature <- function(a) {
  a <- as.numeric(a)
  a[is.na(a)] <- -1
  paste0(openssl::sha256(writeBin(a,raw(),size=8L,endian="little")))
}
key <- function(d,names) do.call(paste,c(d[names],sep="\t"))
row_index <- function(actual,target,names) {
  new <- key(actual,names)
  old <- key(target,names)
  if (anyDuplicated(new) || anyDuplicated(old) || !setequal(new,old)) {
    print(head(setdiff(new,old)))
    print(head(setdiff(old,new)))
    stop("Different estimates or multiplicity")
  }
  match(new,old)
}
reference_sig <- signature(sites$reference)
stopifnot(all(rates$reference==reference_sig))
support_keys <- c("group","split","mode","coverage","method","assay")
summary_keys <- c("mode","coverage","method","group","assay","endpoint","stage")
jack_keys <- c(summary_keys,"split")
omissions <- c("full",paste0("chr",1:19))
data.table::setDTthreads(1L)
coverage <- errors <- switches <- details <- list()
for (i in seq_len(nrow(rates))) {
  phase <- rates$phase[i]
  mode <- rates$mode[i]
  cat("Checking",phase,mode,"\n")
  observed <- granule_rates(read_granule_counts(panels,phase,mode))
  stopifnot(signature(observed$rate)==rates$measured[i],signature(observed$depth)==rates$depth[i],
            sum(is.na(observed$rate))==rates$missing[i])
  dest <- file.path(tables,phase)
  instrument <- file.path(replay,phase)
  archive <- if (phase=="first_six") instrument else file.path(reference,phase)
  path <- function(folder,ending) file.path(folder,paste0(mode,ending))
  load_table <- function(folder,ending="") {
    # A file with only the assay T would otherwise parse as logical TRUE.
    read.delim(path(folder,paste0(ending,".tsv.gz")),colClasses=c(assay="character"))
  }
  data <- load_table(dest,"_coverage")
  expected <- load_table(archive,"_coverage")
  choices <- load_table(instrument,"_members")
  j <- row_index(data,expected,support_keys)
  k <- row_index(data,choices,support_keys)
  stopifnot(all(data[names(expected)]==expected[j,]),all(data$ordered_sha==choices$ordered_sha[k]))
  fit <- data[data$method=="score" & data$lowest>=data$minimum,]
  fit_records <- load_table(instrument,"_fits")
  fit_order <- row_index(fit,fit_records,support_keys)
  stopifnot(identical(fit$ordered_sha,fit_records$ordered_sha[fit_order]))

  # Include partial comparisons that passed only a subset of screens.
  source_draws <- read_npz(path(instrument,"_jackknife.npz"))
  calculated <- readRDS(path(dest,"_deletions.rds"))
  recorded <- aperm(source_draws$moments[fit_order,,,,drop=FALSE],c(3,4,2,1))
  stopifnot(identical(dim(calculated$models),dim(recorded)))
  n <- recorded[1,1,,]
  stopifnot(all(n[1,]==fit$n),all(apply(n,2,min)==fit$lowest),
            all(calculated$models[1,1,,]==n))
  # Normalize every cross-product by the actual number of dyads in
  # that fit. Record both unscaled and normalized maxima.
  differences <- abs(calculated$models-recorded)
  normalized <- sweep(differences,c(3,4),n,"/")
  stopifnot(all(is.finite(normalized)),max(normalized)<=tolerance)
  terms <- load_table(instrument,"_keys")
  draws <- calculated$estimates
  match_draw <- row_index(draws,terms,jack_keys)
  raw <- as.matrix(draws[omissions])
  before <- source_draws$omissions[match_draw,]
  stopifnot(identical(dim(raw),dim(before)),all(is.finite(raw)),max(abs(raw-before))<=tolerance)
  largest <- which(abs(raw-before)==max(abs(raw-before)),arr.ind=TRUE)[1,]
  error_key <- key(draws[largest[1],],jack_keys)
  errors[[i]] <- data.frame(phase,mode,age_model_cells=length(differences),max_sum=max(differences),
         max_per_dyad=max(normalized),deletion_cells=length(raw),max_deletion=max(abs(raw-before)),
         omitted=omissions[largest[2]],largest=paste(strsplit(error_key,"\t")[[1]],collapse=" "))
  # Every direction and interval classification is tracked, including
  # positive or negative signs from cancellation around a true zero.
  rows <- load_table(dest,"_screens")
  expected_rows <- load_table(archive,"_screens")
  index <- row_index(rows,expected_rows,jack_keys)
  screen_error <- abs(rows$estimate-expected_rows$estimate[index])
  stopifnot(max(screen_error)<=tolerance)
  summary <- load_table(dest)
  old <- load_table(archive)
  index <- row_index(summary,old,summary_keys)
  old <- old[index,]
  compare <- c("value","lo","hi","minimum","maximum")
  delta <- abs(as.matrix(summary[compare])-as.matrix(old[compare]))
  limits <- c(tolerance,interval_tolerance,interval_tolerance,tolerance,tolerance)
  stopifnot(all(sweep(delta,2,limits,"<=")))
  classify <- function(x) (x$lo>0)-(x$hi<0)
  switch <- which(sign(summary$value)!=sign(old$value) | classify(summary)!=classify(old))
  if (length(switch)) switches[[i]] <- data.frame(phase,summary[switch,summary_keys],
          old=old$value[switch],new=summary$value[switch],ref_interval=classify(old)[switch],
          new_interval=classify(summary)[switch])
  largest <- which(delta==max(delta),arr.ind=TRUE)[1,]
  details[[i]] <- data.frame(phase,mode,archived=phase!="first_six",sites=nrow(sites$id),
        rates_checked=length(observed$rate),missing=rates$missing[i],
        memberships=nrow(data),unsupported=sum(data$lowest<data$minimum),models=nrow(fit),
        screen_values=nrow(rows),max_screen=max(screen_error),contrasts=nrow(summary),
        differing_cells=sum(delta!=0),max_estimate=max(delta[,"value"]),max_limits=max(delta[,c("lo","hi")]),
        max_range=max(delta[,c("minimum","maximum")]),switches=length(switch),
        largest=paste(c(unlist(summary[largest[1],summary_keys]),compare[largest[2]]),collapse=" "))
  cat(nrow(rows),"screen estimates and",nrow(summary),"contrasts. Maximum",max(delta),"\n")
}
error <- do.call(rbind,errors)
detail <- do.call(rbind,details)
changed <- dplyr::bind_rows(switches)
if (length(switches)) write_precise(changed,file.path(proof,"69gd10_11_switches.tsv"))
write_precise(error,file.path(proof,"69gd10_11_models.tsv"))
write_precise(detail,file.path(proof,"69gd10_11.tsv"))
print(aggregate(cbind(memberships,models,screen_values,contrasts,switches)~phase,detail,sum))
print(aggregate(cbind(max_per_dyad,max_deletion)~phase,error,max))
print(aggregate(cbind(max_screen,max_estimate,max_limits,max_range)~phase,detail,max))
