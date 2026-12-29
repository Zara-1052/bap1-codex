# 39_trans/section_39v1_spaced_anchors.R
# Which particularly strong sites can anchor a trans pileup?
# Unit  one ranked control bin, considered once from highest to lowest signal
# Inputs  39t1 merged 25 kb maps and 31b4–4b native and summary tracks
# Outputs  39_trans/tables/saddle/{spaced.tsv.gz,focus_support.tsv,focus_ranks.tsv.gz}
# Working directory  research/R. Rscript 39_trans/section_39v1_spaced_anchors.R

# The lab's descending sort breaks exact ties by a specific NumPy ordering.
# Select that environment before importing the decimal reader.
if (!nzchar(Sys.getenv("RETICULATE_PYTHON"))) {
    Sys.setenv(RETICULATE_PYTHON=Sys.getenv("HIC_SORT_PYTHON","/home/ubuntu/miniconda3/envs/cooltools/bin/python"))
}
source("39_trans/saddle_inputs.R")
np <- reticulate::import("numpy",convert=FALSE)
profiles <- "31_panels/tables/homer"
ring <- fread(file.path(profiles,"summary_windows.tsv.gz"))[track=="adult_RING1B"]
data <- readRDS(file.path(folder,"bins.rds"))
breadth <- c(.1,.5,2,5,20)
window <- 8L
separation <- 1000000L
control_marks <- c("K119ub","K27me3","RING1B")

# 39v1.1  Fix both the ranking population and the definition of an edge --
# The original helper received no end field. It therefore checked a
# one-base start position against the artifact intervals. Compare with
# testing overlap of the complete measured 25 kb bin as documented.
choose_representatives <- function(track,b,definition) {
    index <- b[track,on=.(chrom,start,end),which=TRUE]
    stopifnot(!anyNA(index),!anyDuplicated(index))
    inside <- if (definition=="start") {
        excluded(track[,.(chrom,start,end=start+1L)])
    } else excluded(track)
    x <- copy(track)
    x[, `:=`(map_id=index,artifact=inside,finite_signal=is.finite(value),valid=b$valid[index])]
    ok <- which(!inside & x$valid & x$finite_signal)
    sort <- as.integer(array_from_file(np$argsort(np$array(rev(x$value[ok])),kind="quicksort")))
    # Reverse both the input and output as in the descending source sort.
    order <- ok[rev(length(ok)-sort)]
    stopifnot(all(diff(x$value[order])<=0))
    x[order,rank:=seq_along(order)]
    threshold <- quantile_cut(x$value[ok],1-breadth/100)
    n <- nrow(b)
    segment <- b[,.(last=max(bin)),by=chrom]
    end_bin <- segment[b,on="chrom",last]
    x[, `:=`(above=FALSE,accepted=FALSE,interior=FALSE,first=NA_integer_,blocks=NA_integer_)]
    candidates <- order[x$value[order]>=min(threshold)]
    x[candidates,above:=TRUE]
    marked <- integer(n)
    distance <- separation %/% 25000L
    for (row in candidates) {
        i <- index[row]
        if (marked[i]!=0L) {
            set(x,i=row,j="blocks",value=marked[i])
            next
        }
        # A rejected edge anchor still prevents a nearby lower-ranked
        # anchor from entering. Spacing precedes the boundary test.
        set(x,i=row,j="accepted",value=TRUE)
        set(x,i=row,j="first",value=which(x$value[row]>=threshold)[1L])
        set(x,i=row,j="interior",value=(b$bin[i]>=window && b$bin[i]+window<=end_bin[i]))
        nearby <- max(1L,i-distance+1L):min(n,i+distance-1L)
        nearby <- nearby[b$chrom[nearby]==b$chrom[i]]
        marked[nearby] <- row
    }
    x[, bin_id:=map_id-1L]
    selected <- x[accepted==TRUE & interior==TRUE][order(rank)]
    checks <- rbindlist(lapply(seq_along(breadth),function(k) {
        data.table(toppct=breadth[k],threshold=threshold[k],eligible=length(ok),
              above=sum(x$value[ok]>=threshold[k]),spaced=sum(x$first<=k,na.rm=TRUE),
              n_anchors=sum(selected$first<=k))
    }))
    list(ranks=x,selected=selected,counts=checks)
}

# 39v1.2  Preserve the alternatives and the missing early RING1B input ----
counts <- ranks <- selection <- list()
for (stage in c("adult","P13")) for (mark in control_marks) {
    if (stage=="P13" && mark=="RING1B") {
        cat("No P13 RING1B control track was staged\n")
        next
    }
    # In spite of their shared folder in the original release, only
    # the two histone tracks lost 191 bins to the 250123 blacklist.
    # The RING1B file uses the default BigWig summary with gaps at zero.
    if (mark=="RING1B") {
        track <- ring[,.(chrom,start=as.numeric(start),end=as.numeric(end),value=export)]
    } else {
        y <- readRDS(file.path(profiles,paste0(stage,"_",mark,"_ctrl.rds")))
        track <- y[,.(chrom,start=as.numeric(start),end=as.numeric(end),value=saddle_input)]
    }
    b <- data$maps[[paste0(stage,"_ctrl")]]
    for (mask in c("start","interval")) {
        result <- choose_representatives(track,b,mask)
        key <- data.table(tp=stage,mark,definition=mask)
        counts[[length(counts)+1L]] <- cbind(key,result$counts)
        selection[[length(selection)+1L]] <- cbind(key,result$selected)
        ranks[[length(ranks)+1L]] <- cbind(key,result$ranks)
    }
}
support <- rbindlist(counts)
print(support[definition=="start",.(tp,mark,toppct,eligible,above,spaced,n_anchors)])
write_precise(support,file.path(folder,"focus_support.tsv"))
write_precise(rbindlist(selection),file.path(folder,"spaced.tsv.gz"))
write_precise(rbindlist(ranks),file.path(folder,"focus_ranks.tsv.gz"))
cat("Saved original and whole-bin anchor selections in",folder,"\n")
