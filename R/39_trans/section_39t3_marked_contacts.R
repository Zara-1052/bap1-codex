# 39_trans/section_39t3_marked_contacts.R
# Do contacts preferentially link high rather than low chromatin ranks?
# Unit  a nonzero Hi-C pixel and its two label classes or genomic segments
# Inputs  39t1 rank labels and weights, 39t2 expectations and 25 kb Coolers
# Outputs  39_trans/tables/saddle/{id}_contacts.rds
# Working directory  research/R. Rscript 39_trans/section_39t3_marked_contacts.R

source("39_trans/saddle_inputs.R")
source("39_trans/saddle_pixels.R")
data <- readRDS(file.path(folder,"bins.rds"))
blocks <- max(data$positions$segment,na.rm=TRUE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
lower <- 3000000L%/%25000L
upper <- 1000000L%/%25000L
near <- 3L
status <- as.integer(data$positions$extended)+as.integer(data$positions$artifact)

# 39t3.1  Each recorded pixel contributes observed over expected ----------
# Ignore the two closest diagonals and separation two in the short
# regime. For long cis start at 3 Mb inclusive. The 1–3 Mb middle
# interval is outside all three of these specific comparisons.
contact_tables <- function(name) {
    record <- samples[id==name]
    b <- data$maps[[name]]
    labels <- membership(data,name)
    expected <- readRDS(file.path(folder,paste0(name,"_expected.rds")))
    map <- open_cooler(record$map)
    on.exit(map$close())
    chunks <- map_chunks(map)
    full <- lapply(labels,function(x) numeric(43L*43L*3L*3L))
    by_segment <- lapply(labels,function(x) numeric(blocks*blocks*4L*3L))
    raw_far <- lapply(labels,function(x) numeric(4L))
    groups <- vector("list",nrow(chunks))
    offsets <- c(0L,cumsum(vapply(expected$cis,nrow,1L)))
    smooth <- unlist(lapply(expected$cis,"[[","smoothed"),use.names=FALSE)
    raw <- unlist(lapply(expected$cis,"[[","raw"),use.names=FALSE)
    for (chunk in seq_len(nrow(chunks))) {
        px <- pixel_chunk(map,chunks[chunk])
        usable <- b$valid[px$i] & b$valid[px$j]
        same <- b$chromosome[px$i]==b$chromosome[px$j]
        dist <- px$j-px$i
        select <- which(usable & (!same | dist>=lower | (dist>=near & dist<upper)))
        if (!length(select)) next
        i <- px$i[select]
        j <- px$j[select]
        band <- 1L + as.integer(same[select]) + as.integer(dist[select]<upper & same[select])
        within <- which(band!=1L)
        a <- b$chromosome[i]
        z <- b$chromosome[j]
        e <- expected$trans[cbind(a,z)]
        index <- offsets[a[within]]+dist[select[within]]+1L
        e[within] <- smooth[index]
        stopifnot(all(is.finite(e)),all(e>0))
        balanced <- px$count[select]*b$weight[i]*b$weight[j]
        value <- balanced/e
        alternative <- numeric(length(i))
        alternative[within] <- balanced[within]/raw[index]
        stopifnot(all(is.finite(alternative[band==2L])))
        mask <- pmax.int(status[i],status[j])
        groups[[chunk]] <- data.table(chunk,trans=sum(band==1L),longcis=sum(band==2L),
                        shortcis=sum(band==3L),artifact=sum(mask==2L))

        # 39t3.2  Preserve every mark-pair label, then sum by segment -----
        # A control partition is reused for the mutant. The alternative
        # partition uses the mutant's own labels at both endpoints.
        for (id in names(labels)) {
            x <- labels[[id]]
            address <- full_address(x[i],x[j],band,mask)
            full[[id]] <- full[[id]] + weighted_counts(address,value,length(full[[id]]))
            component <- segment_contributions(i,j,band,mask,x,value,alternative,b$segment,blocks)
            current <- by_segment[[id]]
            current[component$index] <- current[component$index] + component$values
            by_segment[[id]] <- current
            raw_far[[id]] <- raw_far[[id]] + component$raw
        }
        if (chunk%%20L==0L) cat(name,"through",chunk,"of",nrow(chunks),"pixel blocks\n")
    }

    # 39t3.3  Display the original and additional exclusion counts -------
    totals <- rbindlist(groups)
    print(totals[,lapply(.SD,sum),.SDcols=c("trans","longcis","shortcis","artifact")])
    matrices <- lapply(full,function(x) array(x,c(43L,43L,3L,3L),
              dimnames=list(-1:41,-1:41,regimes,c("outside","wide_only","artifact"))))
    segments <- lapply(by_segment,function(x) array(x,c(blocks,blocks,4L,3L),
              dimnames=list(NULL,NULL,c("high","mixed","added_high","added_mixed"),regimes)))
    result <- list(total=totals,observed=matrices,by_segment=segments,raw_far=raw_far)
    saveRDS(result,file.path(folder,paste0(name,"_contacts.rds")))
    cat("Saved",name,"chromatin contact contributions in",folder,"\n")
    TRUE
}
ids <- chosen_maps()
done <- parallel::mclapply(ids,contact_tables,mc.cores=workers,mc.preschedule=FALSE)
for (i in seq_along(done)) if (!isTRUE(done[[i]])) stop("Failed library ",ids[i]," ",done[[i]])
