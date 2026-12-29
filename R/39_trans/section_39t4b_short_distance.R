# 39_trans/section_39t4b_short_distance.R
# Does ignoring a diagonal also remove its positions from the smoother?
# Unit  a measured 75 kb separation near the lower end of the short band
# Inputs  39t2 diagonals and map weights plus the original 25 kb maps
# Outputs  39_trans/tables/saddle/{id}_lag3.rds with counts and contact changes
# Working directory  research/R. Rscript 39_trans/section_39t4b_short_distance.R

source("39_trans/saddle_inputs.R")
source("39_trans/diagonal_expectations.R")
source("39_trans/saddle_pixels.R")
data <- readRDS(file.path(folder,"bins.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
blocks <- max(data$positions$segment,na.rm=TRUE)
status <- as.integer(data$positions$extended)+as.integer(data$positions$artifact)

# 39t4b.1  Keep a distinction between the original review and the lab ----
# The review removed counts and opportunities at distances zero and one
# before smoothing. The lab's cooltools expected routine ignores contact
# sums but keeps n_valid. With a five-sigma window this affects lag three
# of the short comparison. It does not affect any long-cis observation.
short_adjustment <- function(name) {
    fit <- readRDS(file.path(folder,paste0(name,"_expected.rds")))
    b <- data$maps[[name]]
    old <- current <- numeric(19L)
    for (k in 1:19) {
        previous <- fit$cis[[autosomes[k]]]
        new <- smooth_diagonal(previous$total,previous$possible,keep_ignored_counts=TRUE)
        old[k] <- previous$smoothed[4L]
        current[k] <- new$smoothed[4L]
        stopifnot(identical(previous$smoothed[-(1:4)],new$smoothed[-(1:4)]))
    }
    catalog <- data.table(chrom=autosomes,review=old,lab=current)
    print(head(catalog))

    # 39t4b.2  Recover the 75 kb pixel above each eligible row -------------
    # In the upper triangle a count at lag three must be among the first
    # four records of the left endpoint. If absent, it contributes zero.
    file <- open_cooler(samples[id==name,map])
    on.exit(file$close())
    index <- cooler_index(file,25000L)
    start <- index$first_pixel
    n <- nrow(b)
    observed <- integer(n)
    for (lo in seq.int(1L,n,by=400L)) {
        hi <- min(n,lo+399L)
        left <- lo:hi
        begin <- start[lo]
        end <- start[hi+1L]
        if (begin==end) next
        bin2 <- cooler_values(file[["pixels/bin2_id"]],begin,end)
        k <- cooler_values(file[["pixels/count"]],begin,end)
        for (shift in 0:3) {
            selected <- left[start[left]+shift<start[left+1L]]
            pos <- start[selected]+shift-begin+1L
            here <- which(bin2[pos]==selected-1L+3L)
            observed[selected[here]] <- as.integer(k[pos[here]])
        }
    }
    first <- seq_len(n-3L)
    valid <- b$valid[first] & b$valid[first+3L] & b$chrom[first]==b$chrom[first+3L]
    i <- first[valid]
    j <- i+3L
    c <- b$chromosome[i]
    balanced <- observed[i]*b$weight[i]*b$weight[j]
    mass <- weighted_counts(c,balanced,19L)
    check <- vapply(fit$cis,function(x) x$total[4L],0)
    stopifnot(max(abs(mass-check))<1e-10)
    delta <- balanced/current[c]-balanced/old[c]
    values <- data.table(i=i-1L,j=j-1L,count=observed[i],balanced,review=balanced/old[c],lab=balanced/current[c])
    mask <- pmax.int(status[i],status[j])
    changes <- lapply(membership(data,name),function(label) {
        key <- full_address(label[i],label[j],1L,0L)+43L^2*mask
        table <- array(weighted_counts(key,delta,43L*43L*3L),c(43L,43L,3L))
        segments <- segment_contributions(i,j,rep.int(1L,length(i)),mask,label,delta,
                                          numeric(length(i)),b$segment,blocks)
        segment_matrix <- array(0,c(blocks,blocks,4L))
        segment_matrix[segments$index] <- segments$values
        list(matrix=table,blocks=segment_matrix)
    })
    saveRDS(list(changes=changes,catalog=catalog,values=values),file.path(folder,paste0(name,"_lag3.rds")))
    cat("Saved",name,"all lag-three contacts and the effect of the denominator in",folder,"\n")
    TRUE
}
ids <- chosen_maps()
done <- parallel::mclapply(ids,short_adjustment,mc.cores=workers,mc.preschedule=FALSE)
for (i in seq_along(done)) if (!isTRUE(done[[i]])) stop("Failed library ",ids[i]," ",done[[i]])
