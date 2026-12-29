# 31_panels/historical/section_31p3_draw_regions.R
# Can the earlier permutation design reproduce the scale of the reported effects?
# Unit  a set of randomized genomic intervals, shared across every target
# Inputs  31p1 measured widths and endpoints, 31p2 candidate resampling populations
# Outputs  31_panels/historical/crosswise/draws/{archive}_{index}.rds
# Working directory  research/R. Rscript 31_panels/historical/section_31p3_draw_regions.R
# Independent draws. The original workers' random states were not saved.

source("31_panels/historical/crosswise_inputs.R")
panels <- readRDS(file.path(out,"panels.rds"))
pools <- readRDS(file.path(out,"populations.rds"))
versions <- fread(file.path(out,"versions.tsv"))
folder <- file.path(out,"draws")
dir.create(folder,showWarnings=FALSE)
draws <- 10000L
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
selected <- strsplit(Sys.getenv("HIC_CROSSWISE_RUNS",""),",",fixed=TRUE)[[1L]]
runs <- versions[archive!="March",archive]
if (!length(selected)) selected <- runs
stopifnot(all(selected%in%runs),all(versions$ntimes==draws))

# 31p3.1  Assign one explicit new stream to each permuted query ------------
# The archived runner seeded its parent at 42. Forks did not retain
# their states. The new streams are reproducible independently of worker
# count. They cannot prove historical draw or p-value identity.
design <- rbindlist(lapply(runs,function(k) {
    a <- names(panels[[k]]$query)
    data.table(archive=k,position=seq_along(a),source=a)
}))
set.seed(42L)
design[, seed := sample.int(.Machine$integer.max,.N)]
fwrite(design,file.path(out,"new_streams.tsv"),sep="\t")
print(head(design))

# 31p3.2  Sample complete observed regions without replacement -----------
# For a large query draw the smaller complement, then subtract its
# counts from the totals. The selected subset remains exactly uniform.
sample_regions <- function(counts,size) {
    N <- nrow(counts)
    stopifnot(size<=N)
    omitted <- size>N/2
    take <- if (omitted) N-size else size
    all <- colSums(counts)
    values <- matrix(0L,draws,ncol(counts),dimnames=list(NULL,colnames(counts)))
    for (j in seq_len(draws)) {
        index <- sample.int(N,take)
        sums <- colSums(counts[index,,drop=FALSE])
        values[j,] <- if (omitted) all-sums else sums
        if (j==1L) first <- if (omitted) setdiff(seq_len(N),index) else index
    }
    list(values=values,example=first)
}

# 31p3.3  Historical spatial draws, with a common chromosome index --------
# The original chose a rounded coordinate across concatenated autosomes,
# rejecting intervals that straddle a chromosome or overlap its mask.
# Its strict inequalities miss a one-base intersection at either end.
# Test that boundary separately, with the same initial seed.
limits <- cumsum(as.numeric(genome$end))
prior <- c(0,head(limits,-1L))
offset <- (seq_along(limits)-1L)*2e8
ends <- function(x) {
    begin <- offset[match(x$chrom,autosomes)]
    list(left=sort(begin+x$start),right=sort(begin+x$end))
}
masked <- ends(merge_bed(mask))
genomic_trial <- function(query,target,use_mask,correct=FALSE) {
    width <- query$end-query$start
    n <- length(width)
    pending <- seq_len(n)
    starts <- numeric(n)
    total <- tail(limits,1L)
    while (length(pending)) {
        span <- width[pending]-1L
        position <- round(runif(length(pending))*(total-span))
        ch <- findInterval(position-1,limits)+1L
        left <- position-prior[ch]-1+offset[ch]
        reject <- position+span>limits[ch]
        if (use_mask) {
            # BED mask starts and ends map directly to half-open
            # coordinates. The older two strict tests shift by one.
            edge <- as.integer(!correct)
            reject <- reject | findInterval(left+width[pending]-1L-edge,masked$left)>
                               findInterval(left+edge,masked$right)
        }
        if (correct) reject <- reject | position==0
        starts[pending[!reject]] <- left[!reject]
        pending <- pending[reject]
    }
    count <- vapply(target,function(x) {
       sum(findInterval(starts+width-1,x$left)-findInterval(starts,x$right))
    },0)
    list(count=count,left=starts)
}
draw_genome <- function(query,targets,mask,correct) {
    index <- lapply(targets,ends)
    result <- matrix(0L,draws,length(index),dimnames=list(NULL,names(index)))
    for (j in seq_len(draws)) {
        this <- genomic_trial(query,index,mask,correct)
        result[j,] <- this$count
        if (j==1L) first <- this$left
    }
    list(values=result,example=first)
}

# 31p3.4  Keep trials and an inspectable first allocation ----------------
simulate <- function(i) {
    task <- design[i]
    name <- task$archive
    d <- panels[[name]]
    query <- d$query[[task$source]]
    method <- versions[archive==name,ranFUN]
    set.seed(task$seed)
    corrected <- NULL
    if (method=="resampleRegions") {
        initial <- sample_regions(pools[[name]]$counts,nrow(query))
    } else {
        mask_active <- method=="randomizeRegionsMasked"
        initial <- draw_genome(query,d$target,mask_active,FALSE)
        set.seed(task$seed)
        corrected <- draw_genome(query,d$target,mask_active,TRUE)
    }
    path <- file.path(folder,paste0(name,"_",task$position,".rds"))
    saveRDS(list(task=task,method=method,initial=initial,corrected=corrected),path)
    cat("Saved",name,task$source,draws,"draws in",path,"\n")
    TRUE
}
tasks <- which(design$archive %in% selected)
done <- parallel::mclapply(tasks,simulate,mc.cores=workers,mc.preschedule=FALSE)
for (i in seq_along(done)) if (!isTRUE(done[[i]])) stop("Failed query ",tasks[i]," ",done[[i]])
