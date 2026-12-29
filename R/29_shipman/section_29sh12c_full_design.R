# 29_shipman/section_29sh12c_full_design.R
# Which parts of the planned six-run reference comparison can actually be estimated?
# Unit    three sampled inputs and three sampled IPs for each complete reference
# Inputs  29sh08 fragment records, 29sh04 groups, 29sh12 mask fractions and optional newly staged 29sh08b mappings
# Outputs the independent endpoint recount, complete-library contrasts for estimable designs and missing-run roster
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh12c_full_design.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_shipman/input_profiles.R")
profiles <- readRDS(file.path(out,"deposited.rds"))
counts <- readRDS(file.path(out,"sampled.rds"))
selectors_used <- fread(file.path(out,"selectors.tsv"))[condition=="QuiKO"]
filters <- c("mq3","mq30","dedup")
mask <- fread(file.path(out,"reference_mask.tsv.gz"))
runs <- fread(file.path(out,"read_sources.tsv"))
folder <- file.path(out,"fragments")
optional <- Sys.getenv("BAP1_SHIPMAN_ALIGN")
metrics <- c("mq3","mq30","dedup")

# 29sh12c.1  Repeat the independent sorted search of the earlier plan ----
# The original proposal required all three IP and three input arrays
# for each genome. Preserve that denominator. Count any available
# partial mappings for the assignment check even when a fit cannot run.
recount <- function(fragments,grid) {
  x <- copy(fragments)
  setorder(x,ch,left,span,mapq)
  x[,midpoint:=left+(span-1L)%/%2L]
  x[,repeated:=duplicated(x,by=c("ch","left","span"),fromLast=TRUE)]
  keep <- list(mq3=x$mapq>=3L,mq30=x$mapq>=30L,dedup=x$mapq>=30L & !x$repeated)
  lapply(keep,function(flag) {
    result <- integer(nrow(grid))
    for (j in 1:19) {
      rows <- which(grid$chrom==paste0("chr",j))
      pos <- sort(x$midpoint[flag & x$ch==j],method="radix")
      result[rows] <- findInterval(grid$end[rows],pos,left.open=TRUE)-
                      findInterval(grid$start[rows],pos,left.open=TRUE)
    }
    result
  })
}
census <- values <- list()
for (version in c("hard","full")) for (i in seq_len(nrow(runs))) {
  r <- runs[i]
  label <- paste(version,r$accession,sep="_")
  path <- file.path(folder,paste0(label,".rds"))
  substitute_path <- file.path(optional,r$accession,paste0(version,".rds"))
  supplied <- file.exists(path)
  staged <- nzchar(optional) && file.exists(substitute_path) && !supplied
  census[[label]] <- cbind(r[,.(accession,gsm,mark,rep)],reference=version,retained=supplied,staged=staged)
  if (!supplied && !staged) next
  fragment <- if (supplied) readRDS(path) else readRDS(substitute_path)$fragments
  sums <- recount(fragment,profiles$grid)
  for (rule in metrics) {
    column <- paste(version,rule,r$mark,r$rep,sep="_")
    if (supplied && !identical(sums[[rule]],as.integer(counts[,column]))) stop("Independent recount ",column)
    values[[column]] <- sums[[rule]]
  }
  cat(label,nrow(fragment),"templates independently recounted.\n")
}
available <- rbindlist(census)
print(available[!retained & !staged])
write_precise(available,file.path(out,"six_run_design.tsv"))
eligible <- available[,.(complete=all(retained | staged)),by=reference][complete==TRUE,reference]
stopifnot("hard" %in% eligible)
panel <- do.call(cbind,values)

# 29sh12c.2  Estimate only complete groups ----
# Compare the IP and input sets under each available reference,
# retaining library-specific ratios before the Welch contrast. If
# all six second-reference mappings are later supplied, the paired
# change is calculated within each library before comparing groups.
results <- libraries <- list()
for (i in seq_len(nrow(selectors_used))) {
  choice <- selectors_used[i]
  id <- with(choice,choice_id(region,condition,selector,rep))
  design <- readRDS(file.path(out,"matches",paste0(id,".rds")))
  rows <- design$row0+1L
  chrom <- profiles$grid$chrom[rows]
  stopifnot(all(mask$row0[rows]==design$row0))
  for (method in adjustments) {
    w <- design$weights[[method]]
    label <- choice[,.(region,selector,rep,adjustment=method,n=length(rows),
       n_high=sum(w$high>0),n_low=sum(w$low>0),hidden_high=sum(w$high*mask$hidden[rows]),
       hidden_low=sum(w$low*mask$hidden[rows]))]
    for (filter in metrics) {
      measures <- list()
      for (ref in eligible) for (assay in c("input","H3K36me3")) {
        signal <- sampled_counts(panel,rows,assay,filter,ref)
        z <- profile_ratios(chrom,w,signal)
        key <- paste(id,method,filter,ref,assay)
        libraries[[key]] <- cbind(label,method=filter,reference=ref,assay=assay,
               library=1:3,high=z$high,low=z$low,ratio=z$log2_ratio,
               nz_high=colSums(signal[w$high>0,,drop=FALSE]>0),nz_low=colSums(signal[w$low>0,,drop=FALSE]>0))
        measures[[paste(ref,assay)]] <- z
      }
      if ("full" %in% eligible) for (assay in c("input","H3K36me3")) {
        a <- measures[[paste("hard",assay)]]
        b <- measures[[paste("full",assay)]]
        measures[[paste("change",assay)]] <- list(log2_ratio=b$log2_ratio-a$log2_ratio,omitted=b$omitted-a$omitted)
      }
      for (ref in c(eligible,if ("full" %in% eligible) "change")) {
        effect <- mean_difference(measures[[paste(ref,"input")]],measures[[paste(ref,"H3K36me3")]])
        setnames(effect,c("input_mean","ip_mean","effect"),c("input","ip","estimate"))
        key <- paste(id,method,filter,ref)
        results[[key]] <- cbind(label,method=filter,reference=ref,effect)
      }
    }
  }
}
estimates <- rbindlist(results)
print(estimates[region=="intergenic" & selector=="H3K27me3" & adjustment=="adjusted",
         .(rep,method,reference,hidden_high,hidden_low,input,ip,estimate,low,high)])
write_precise(estimates,file.path(out,"complete_reference_effects.tsv"))
write_precise(rbindlist(libraries),file.path(out,"complete_reference_libraries.tsv.gz"))
cat("Complete six-run designs",eligible,". See six_run_design.tsv for missing rows.\n")
