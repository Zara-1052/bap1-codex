# 39_trans/section_39t8_individual_marks.R
# Does each animal show the contact pattern suggested by the merged maps?
# Unit  one 25 or 100 kb measured pixel in one individual library
# Inputs  separate 100 kb maps from 33g1 and 25 kb adult validation maps,
#         31b4 BigWig means at each resolution
# Outputs  39_trans/tables/saddle/animals/{age}_{library}_{resolution}.rds
# Working directory  research/R. Rscript 39_trans/section_39t8_individual_marks.R

source("39_trans/saddle_inputs.R")
source("shared/decimal_input.R")
profiles <- "31_panels/tables/homer"
source("39_trans/diagonal_expectations.R")
source("39_trans/saddle_pixels.R")
target <- file.path(folder,"animals")
dir.create(target,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
samples <- fread("33_compartments/tables/trans_sources.tsv")[grepl("_M[123]$",id)]
samples[, `:=`(age=sub("_.*","",id),library=sub("^[^_]+_","",id),resolution=100L)]
adult <- copy(samples[age=="adult"])
adult[, `:=`(file=gsub("100kb","25kb",file,fixed=TRUE),resolution=25L)]
samples <- rbind(samples,adult)
samples[, `:=`(map_id=paste(id,resolution,sep="_"),group=sub("_M.*","",library))]
stopifnot(all(file.exists(samples$file)),!anyDuplicated(samples$map_id))

# 39t8.1  Rank exact signal percentiles within each measurable set --------
# This per-animal sensitivity uses the highest and lowest deciles of
# usable signal. Those include extreme sites omitted by the saddle cells.
track_groups <- function(b,stage,kb,group) {
    included <- b$valid & !excluded(b)
    labels <- thresholds <- list()
    tracks <- if (group=="ctrl") "ctrl" else c("ctrl","mut")
    for (mark in marks) for (condition in tracks) {
        key <- paste(mark,condition,sep="_")
        filename <- paste0(stage,"_",key,".rds")
        if (kb==25L) {
            track <- readRDS(file.path(profiles,filename))
            signal <- track$trans_input
        } else {
            track <- readRDS(file.path(profiles,"coarse",filename))$kb100
            signal <- reparse_decimal(data.frame(value=track$value))$value
        }
        idx <- b[track,on=.(chrom,start,end),which=TRUE]
        stopifnot(!anyNA(idx),!anyDuplicated(idx))
        values <- rep(NA_real_,nrow(b))
        values[idx] <- signal
        use <- included & is.finite(values)
        limits <- quantile_cut(values[use],c(.1,.9))
        low <- use & values<=limits[1]
        high <- use & values>=limits[2]
        stopifnot(!any(high & low))
        labels[[key]] <- as.integer(high)+2L*as.integer(low)
        thresholds[[key]] <- data.table(mark,condition,low=limits[1],high=limits[2],
                  available=sum(use),n_low=sum(low),n_high=sum(high))
    }
    list(labels=labels,thresholds=rbindlist(thresholds))
}

# 39t8.2  Include every valid pair in the expected contact rate -----------
# The first 361 positions refer to ordered chromosome codes, of which
# only the upper triangle is used. Further rows are separated by cis lag.
measure_library <- function(name) {
    row <- samples[map_id==name]
    cis <- row$resolution==100L
    h <- open_cooler(row$file)
    on.exit(h$close())
    b <- map_bins(h,row$resolution*1000L)
    b[, valid:=autosome & is.finite(weight)]
    groups <- track_groups(b,row$age,row$resolution,row$group)
    assignments <- groups$labels
    chunks <- map_chunks(h)
    width <- if (cis) max(tabulate(b$chromosome,19L)) else 0L
    size <- 361L+19L*width
    mass <- numeric(size)
    classes <- lapply(assignments,function(x) numeric(2L*size))
    for (chunk in seq_len(nrow(chunks))) {
        p <- pixel_chunk(h,chunks[chunk])
        same <- b$chromosome[p$i]==b$chromosome[p$j]
        keep <- which(b$valid[p$i] & b$valid[p$j] &
               (!same | (cis & p$j-p$i >= 30L)))
        if (!length(keep)) next
        i <- p$i[keep]
        j <- p$j[keep]
        a <- b$chromosome[i]
        z <- b$chromosome[j]
        index <- (pmin.int(a,z)-1L)*19L+pmax.int(a,z)
        own <- which(a==z)
        index[own] <- 362L+(a[own]-1L)*width+j[own]-i[own]
        value <- p$count[keep]*b$weight[i]*b$weight[j]
        mass <- mass + weighted_counts(index,value,size)
        for (tag in names(assignments)) {
            x <- assignments[[tag]]
            left <- x[i]
            right <- x[j]
            use <- which((left==1L & right>0L) | (right==1L & left>0L))
            mixed <- left[use]!=right[use]
            code <- index[use]+size*as.integer(mixed)
            classes[[tag]] <- classes[[tag]]+weighted_counts(code,value[use],2L*size)
        }
    }

    # 39t8.3  Recover structural zeroes from eligible positions ----------
    chrom_counts <- function(z) as.numeric(tabulate(b$chromosome[z],19L))
    opportunities <- function(x,y,identical_groups) {
        a <- chrom_counts(x)
        z <- chrom_counts(y)
        product <- outer(a,z)
        if (!identical_groups) product <- product+t(product)
        product[lower.tri(product,diag=TRUE)] <- 0
        result <- c(as.vector(t(product)),numeric(size-361L))
        if (cis) for (k in 1:19) {
            use <- which(b$chromosome==k)
            diagonal <- lag_counts(x[use],y[use])
            if (!identical_groups) diagonal <- diagonal+lag_counts(y[use],x[use])
            result[361L+(k-1L)*width+seq_along(diagonal)] <- diagonal
        }
        result
    }
    all <- opportunities(b$valid,b$valid,TRUE)
    expected <- mass/all
    eligible <- is.finite(expected) & expected>0
    values <- list()
    for (mark in marks) for (partition in c("fixedctrl","own")) {
        tag <- positions_for_mark(mark,partition,row$group)
        x <- assignments[[tag]]
        pair <- opportunities(x==1L,x==1L,TRUE)
        opposite <- opportunities(x==1L,x==2L,FALSE)
        for (mode in if (cis) c("trans","longcis") else "trans") {
            use <- which(eligible & ((seq_len(size)>361L)==(mode=="longcis")))
            high <- sum(classes[[tag]][use]/expected[use])/sum(pair[use])
            mixed <- sum(classes[[tag]][use+size]/expected[use])/sum(opposite[use])
            values[[length(values)+1L]] <- data.table(timepoint=row$age,res_kb=row$resolution,
                  library=row$library,group=row$group,corner_pct=10,partition,regime=mode,
                  mark,hh=sum(pair[use]),hl=sum(opposite[use]),high,mixed,score=high/mixed)
        }
    }
    scores <- rbindlist(values)
    saveRDS(list(scores=scores,thresholds=groups$thresholds,labels=assignments,
                  bins=b[,.(chrom,start,end,valid)],observed=classes,expected=expected,
                  possible=all),file.path(target,paste0(name,".rds")))
    cat("Saved",name,"contact scores, labels and denominators in",target,"\n")
    TRUE
}
ids <- chosen_maps(samples$map_id)
done <- parallel::mclapply(ids,measure_library,mc.cores=workers,mc.preschedule=FALSE)
for (i in seq_along(done)) if (!isTRUE(done[[i]])) stop("Failed library ",ids[i]," ",done[[i]])
