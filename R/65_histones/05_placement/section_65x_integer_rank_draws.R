# 65_histones/05_placement/section_65x_integer_rank_draws.R
# Can direct uniform placements recover the analytic pair expectations?
# Unit    One reassignment of each fully supported query at its fixed width.
# Inputs  65w full-peak sets and 65w4 analytic placement expectations.
# Outputs 65_histones/05_placement/tables/{draws.tsv.gz,simulated.tsv,
#         position_hashes.tsv,exhaustive_ranks.tsv}.
# From research/R in mariner_env run
# Rscript 65_histones/05_placement/section_65x_integer_rank_draws.R

source("31_panels/panel_intervals.R")
source("shared/formats.R")
source("shared/precision.R")
# For the separately staged 65w7 sensitivity use HISTONE_COORDINATES=adult_full
# or HISTONE_COORDINATES=ub_reports. The default retains the 65w archive.
variant <- Sys.getenv("HISTONE_COORDINATES","archive")
stopifnot(variant %in% c("archive","adult_full","ub_reports"))
folder <- "65_histones/05_placement/tables"
if (variant!="archive") folder <- file.path(dirname(folder),"coordinates",variant)
np <- reticulate::import("numpy",convert=FALSE)
seed <- 11472L
rng <- np$random$default_rng(seed)
repeats <- 16L
batches <- 32L
tasks <- list(S1G_candidate=c("Dev_up","Dev_dn","GenoLate_up","GenoLate_dn"),
              H2AZ=c("glH2Az_up","glH2Az_dn","glH2Azub_up","glH2Azac_up"))
encode <- function(d) {
  offset <- (match(d$chrom,autosomes)-1L)*1e9
  stopifnot(!anyNA(offset),all(d$end<1e9))
  list(left=d$start+offset,right=d$end+offset)
}

# 1. Give each legal start one integer rank, beginning with the
# longest contiguous segment. Ties retain their staged order.
prepare <- function(space,width) {
  x <- encode(space)
  order <- order(x$left)
  stopifnot(all(x$left[order[-1L]]>x$right[head(order,-1L)]))
  index <- order(x$left-x$right,method="radix")
  length_bp <- x$right[index]-x$left[index]
  prefix <- c(0,cumsum(length_bp))
  number <- findInterval(-width,-length_bp)
  total <- prefix[number+1L]-(width-1)*number
  stopifnot(all(number>0L),all(total>0),all(total<.Machine$integer.max))
  list(left=x$left[index],right=x$right[index],prefix=prefix,number=number,total=total)
}

# 2. The first j segments contain prefix[j+1] - (width-1)*j sites.
# Find the largest j for which that cumulative count is no greater
# than the chosen rank. The excess determines the local start.
locate <- function(width,parameters,ranks) {
  lower <- integer(length(ranks))
  upper <- rep.int(parameters$number,length(ranks)/length(width))
  stopifnot(all(ranks>=0),all(ranks<parameters$total))
  while (any(upper-lower>1L)) {
    mid <- (upper+lower)%/%2L
    passed <- parameters$prefix[mid+1L]-(width-1)*mid<=ranks
    lower[passed] <- mid[passed]
    upper[!passed] <- mid[!passed]
  }
  skip <- parameters$prefix[lower+1L]-(width-1)*lower
  start <- parameters$left[lower+1L]+ranks-skip
  stopifnot(all(start>=parameters$left[lower+1L]),all(start+width<=parameters$right[lower+1L]))
  list(left=start,right=start+width)
}

# 3. Enumerate rather than sample the toy genome. Check every starting
# rank across all 11 widths, including widths with only one placement.
small <- data.frame(chrom=c("chr1","chr1","chr3","chr2"),start=c(5,12,16,2),end=c(7,19,27,4))
toy <- do.call(rbind,lapply(1:11,function(w) {
  ends <- encode(small)
  expected <- unlist(lapply(seq_len(nrow(small)),function(i) {
    if (ends$right[i]-ends$left[i]>=w) seq(ends$left[i],ends$right[i]-w)
  }))
  width <- rep(w,length(expected))
  p <- prepare(small,width)
  ranks <- seq_along(width)-1L
  exact <- locate(width,p,ranks)
  stopifnot(all(p$total==length(expected)),identical(sort(exact$left),sort(as.numeric(expected))),
            all(exact$right-exact$left==w))
  data.frame(width,rank=ranks,start=exact$left,end=exact$right)
}))
write_precise(toy,file.path(folder,"exhaustive_ranks.tsv"))

# 4. One stream spans the eight named sets, in the order printed
# above. Every replicate is shared by the two target directions.
# Hash the complete ordered coordinates of each batch for verification.
hash <- function(x) digest::digest(writeBin(as.numeric(x),raw(),size=8,endian="little"),
                                   algo="sha256",serialize=FALSE)
one_query <- function(name,sets,space,target_names) {
  q <- sets[[name]]
  widths <- q$end-q$start
  inside <- overlapsAny(as_ranges(q),as_ranges(space),type="within")
  stopifnot(all(inside))
  p <- prepare(space,widths)
  targets <- lapply(sets[target_names],encode)
  targets <- lapply(targets,function(x) list(left=sort(x$left),right=sort(x$right)))
  hashes <- counts <- list()
  for (batch in seq_len(batches)) {
    dimensions <- reticulate::tuple(repeats,as.integer(length(widths)))
    sampled <- rng$integers(low=0L,high=as.integer(p$total),size=dimensions,dtype="int64")
    ranks <- as.numeric(t(array_from_file(sampled)))
    d <- locate(widths,p,ranks)
    hashes[[batch]] <- data.frame(query=name,batch,n=length(ranks),
                               left=hash(d$left),right=hash(d$right))
    counts[[batch]] <- vapply(targets,function(y) {
      n <- findInterval(d$right,y$left,left.open=TRUE)-findInterval(d$left,y$right)
      colSums(matrix(n,nrow=length(widths)))
    },numeric(repeats))
  }
  list(hashes=do.call(rbind,hashes),counts=do.call(rbind,counts))
}

# 5. Compare the simulated mean with the analytic expectation in
# Monte Carlo standard errors. The central interval describes random
# placement variability under the stated geometry.
summary <- trials <- hashes <- list()
for (study in names(tasks)) {
  d <- readRDS(file.path(folder,paste0(study,".rds")))$masked
  expected <- read.delim(file.path(folder,paste0(study,"_fullpeak_pairs.tsv")))
  for (name in tasks[[study]]) {
    group <- sub("_(up|dn)$","",name)
    target <- if (study=="H2AZ") "glK119ub" else if (group=="Dev") "GenoLate" else "Dev"
    definitions <- paste0(target,c("_up","_dn"))
    result <- one_query(name,d$fullpeak,d$universe[[group]],definitions)
    hashes[[name]] <- result$hashes
    for (ref in definitions) {
      obs <- expected[expected$query==name & expected$target==ref,]
      y <- result$counts[,ref]
      stopifnot(nrow(obs)==1L,obs$n==obs$archived_n,sd(y)>0)
      key <- paste(name,ref)
      summary[[key]] <- data.frame(study,query=name,target=ref,n=obs$n,pairs=obs$pairs,
           prediction=obs$legal_expected,mean=mean(y),sd=sd(y),
           mc_SE_units=(mean(y)-obs$legal_expected)*sqrt(length(y))/sd(y),
           low=unname(quantile(y,.025)),high=unname(quantile(y,.975)))
      trials[[key]] <- data.frame(study,query=name,target=ref,trial=seq_along(y),pairs=y)
    }
    cat(format(Sys.time()),study,name,nrow(d$fullpeak[[name]])*repeats*batches,"placements\n")
  }
}
positions <- do.call(rbind,hashes)
positions$index <- seq_len(nrow(positions))
results <- do.call(rbind,summary)
print(results)
write_precise(positions,file.path(folder,"position_hashes.tsv"))
write_precise(results,file.path(folder,"simulated.tsv"))
write_precise(do.call(rbind,trials),file.path(folder,"draws.tsv.gz"))
cat("Saved",sum(positions$n),"legal placements as hashes, with every pair count in",folder,"\n")
