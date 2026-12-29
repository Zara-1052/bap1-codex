# verification/rna/check_69gd15_16.R
# Rscript verification/rna/check_69gd15_16.R from research/R in mariner_env
# Underlying positions and memberships must be exact. Direct two-pool
# averages allow 1e-12 point for evaluation order. For least-squares
# results compare QR and SVD to 1e-9 per estimate and all t limits to
# 1e-8. Historical tables store 12 significant digits.
source("shared/formats.R")
source("shared/precision.R")
source("69_granule_dna/age_series.R")
folder <- "69_granule_dna/tables"
proof <- "verification/rna"
replay <- Sys.getenv("GRANULE_SHARED_REPLAY",file.path(proof,"iterations/granule/shared"))
archive <- "../investigations/granule_dna/results"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
data <- readRDS(file.path(folder,"shared_input.rds"))
sites <- read.delim(file.path(folder,"shared_sites.tsv.gz"))
coverage <- read.delim(file.path(folder,"shared_ages_coverage.tsv"))
draws <- readRDS(file.path(folder,"shared_deletions.rds"))
summary <- read.delim(file.path(folder,"shared_ages.tsv"))

# Use the original sampled panel, including sites outside the granule
# target list, to check chromosomal and local row order from both ends.
panel <- read_parquet("../investigations/direction/results/em_panel.parquet")
stopifnot(nrow(data$panel)==nrow(panel),all(data$panel[names(panel)]==panel))
stored <- read_npz(file.path(replay,"shared_design.npz"))$x
stopifnot(identical(dim(data$design),dim(stored)),max(abs(data$design-stored))<=1e-11)
matched <- list()
for (chr in paste0("chr",1:19)) {
  x <- read_npz(file.path(work,"retained/granule_dna/panels/all",paste0(chr,".npz")))
  i <- which(panel$chrom==chr)
  j <- match(panel$pos0[i],x$site)
  stopifnot(identical(is.na(j),is.na(sites$external_row[i])))
  hit <- which(!is.na(j))
  depth <- x$counts[1,j[hit],,,1]+x$counts[1,j[hit],,,2]
  y <- 100*x$counts[1,j[hit],,,2]/depth
  stopifnot(all(sites$external_depth[i[hit]]==apply(depth,1,min)),
            all(data$external[i[hit],,,"untyped"]==0))
  stopifnot(isTRUE(all.equal(unname(data$external[i[hit],,,"T"]),unname(y[,c(1,3),]),
                            tolerance=0,check.attributes=FALSE)),
            isTRUE(all.equal(unname(data$external[i[hit],,,"M"]),unname(y[,c(2,4),]),
                            tolerance=0,check.attributes=FALSE)))
  matched[[chr]] <- data.frame(chrom=chr,total=length(i),matched=length(hit),
         unmatched=sum(is.na(j)),selected_only_by_background=sum(!panel$tail[i[hit]]),
         assay_cells=length(y),max_design_error=max(abs(data$design[i,]-stored[i,])))
}
# Noncovered percentages may use either NaN or NA in the inputs.
stopifnot(all(data$depth==sites$common_depth),all(data$depth[is.na(sites$external_row)]==0L))
keys <- read.delim(file.path(replay,"shared_keys.tsv"))
record <- read.delim(file.path(archive,"shared_ages_coverage.tsv"))
record$eligible <- as.logical(record$eligible)
stopifnot(nrow(coverage)==nrow(record),all(coverage[names(record)]==record),
          all(keys[c("group","minimum","rule","screen","n","ordered_sha")]==
              coverage[c("group","minimum","rule","screen","n","ordered_sha")]))
results <- list()
for (i in seq_len(nrow(keys))) {
  k <- keys[i,]
  id <- read_npz(file.path(replay,paste0("shared",k$model,"_ids.npz")))$ids+1L
  stopifnot(identical(id,draws$indices[[i]]),sum(!data$panel$tail[id])==coverage$background_only[i])
  if (!coverage$eligible[i]) next
  fit <- read_npz(file.path(replay,paste0("shared",k$model,"_fit.npz")))
  actual <- shared_outcomes(data,as.character(k$screen),id)
  stopifnot(identical(dim(actual),dim(fit$responses)),identical(dim(draws$estimates[[i]]),dim(fit$omissions)))
  delta <- abs(actual-fit$responses)
  err <- abs(draws$estimates[[i]]-fit$omissions)
  worst <- which(err==max(err),arr.ind=TRUE)[1,]
  stopifnot(max(delta)<=1e-12,max(err)<=1e-9)
  results[[length(results)+1L]] <- data.frame(k,response_cells=length(delta),max_response=max(delta),
      coefficient_cells=length(err),max_estimate=max(err),worst_omission=worst[1]-1L,
      worst_effect=age_effects[worst[2]],worst_field=age_forms[worst[3]])
}
checks <- lapply(c("shared_ages.tsv","shared_full.tsv"),function(file) {
  ref <- read.delim(file.path(if (file=="shared_ages.tsv") archive else replay,file))
  key <- c("group","minimum","rule","effect","field","n_min","n_max")
  stopifnot(nrow(summary)==nrow(ref),all(summary[key]==ref[key]))
  columns <- setdiff(names(ref),key)
  delta <- abs(as.matrix(summary[columns])-as.matrix(ref[columns]))
  tolerance <- ifelse(columns %in% c("lo","hi"),1e-8,1e-9)
  stopifnot(all(sweep(delta,2,tolerance,"<=")))
  worst <- which(delta==max(delta),arr.ind=TRUE)[1,]
  data.frame(file,rows=nrow(summary),cells=length(delta),differing=sum(delta!=0),maximum=max(delta),
             worst_row=worst[1],column=columns[worst[2]],
             signs=sum(sign(summary$estimate)!=sign(ref$estimate)),
             thresholds=sum((summary$lo>0)!=(ref$lo>0) | (summary$hi<0)!=(ref$hi<0)))
})
fits <- do.call(rbind,results)
matches <- do.call(rbind,matched)
totals <- do.call(rbind,checks)
print(colSums(matches[2:6]))
print(colSums(fits[c("response_cells","coefficient_cells")]))
print(totals)
write_precise(matches,file.path(proof,"69gd15.tsv"))
write_precise(fits,file.path(proof,"69gd16_models.tsv"))
write_precise(totals,file.path(proof,"69gd16.tsv"))
