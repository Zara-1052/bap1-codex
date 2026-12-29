# 39_trans/section_39t2_expected_counts.R
# How can contact strength be compared across distance and chromosomes?
# Unit  one cis diagonal or one unordered chromosome pair in a 25 kb map
# Inputs  39t1 map positions, ICE weights and raw merged 25 kb Coolers
# Outputs  39_trans/tables/saddle/{id}_expected.rds and {id}_support.tsv
# Working directory  research/R. Rscript 39_trans/section_39t2_expected_counts.R

source("39_trans/saddle_inputs.R")
source("39_trans/diagonal_expectations.R")
data <- readRDS(file.path(folder,"bins.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
lower <- 3000000L %/% 25000L

# 39t2.1  Check a short stretch of usable bins without convolution --------
x <- data$maps$adult_ctrl[chrom=="chr1",valid]
for (distance in c(0L,1L,lower,1000L,length(x)-1L)) {
    i <- seq_len(length(x)-distance)
    direct <- sum(x[i] & x[i+distance])
    stopifnot(direct==lag_counts(x)[distance+1L])
    cat("chr1 separation",distance,"eligible count",direct,"\n")
}

# 39t2.2  Track the first failed expectation-support check separately -----
# A raw far diagonal may contain no valid pairs or no reads. The first
# independent run required over 99% usable diagonals on each chromosome.
# Keep its failure visible and retain the exact supported range instead.
expectations <- function(name) {
    path <- samples[id==name,map]
    b <- data$maps[[name]]
    fit <- map_expectations(path,b)
    support <- rbindlist(lapply(fit$cis,function(d) {
        x <- d[lag>=lower]
        raw <- is.finite(x$raw) & x$raw>0
        smoothed <- is.finite(x$smoothed) & x$smoothed>0
        data.table(total=nrow(x),raw_missing=sum(!raw),smoothed_missing=sum(!smoothed),
                   raw_fraction=mean(raw),first_pass=mean(raw)>.99,
                   absent_pairs=sum(x$possible==0),zero_counts=sum(x$possible>0 & x$total==0))
    }),idcol="chrom")
    print(support[1:3])
    print(support[,.(failed=sum(!first_pass),raw_missing=sum(raw_missing),
                    smoothed_missing=sum(smoothed_missing))])
    write_precise(support,file.path(folder,paste0(name,"_support.tsv")))
    saveRDS(fit,file.path(folder,paste0(name,"_expected.rds")))
    cat("Saved",name,"expected counts and support in",folder,"\n")
    TRUE
}
ids <- chosen_maps()
done <- parallel::mclapply(ids,expectations,mc.cores=workers,mc.preschedule=FALSE)
for (i in seq_along(done)) if (!isTRUE(done[[i]])) stop("Failed map ",ids[i]," ",done[[i]])
