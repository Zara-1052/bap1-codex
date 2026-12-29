# 39_trans/section_39v2_trans_pileups.R
# Which contact counts support the apparent loss of a focal interaction?
# Unit  a pair of offsets from two control-selected anchors on different chromosomes
# Inputs  39v1 selected windows, 39t1 25 kb maps and 39t2 trans expectations
# Outputs  39_trans/tables/saddle/{id}_pileups.tsv and {id}_pileup_bins.tsv.gz
# Working directory  research/R. Rscript 39_trans/section_39v2_trans_pileups.R

source("39_trans/saddle_inputs.R")
data <- readRDS(file.path(folder,"bins.rds"))
selection <- fread(file.path(folder,"spaced.tsv.gz"))
breadth <- c(.1,.5,2,5,20)
radius <- 8L
side <- 2L*radius+1L
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 39v2.1  Check whether changing the artifact overlap altered any anchor --
# Because the two historical masks retain exactly the same centers, one
# set of pileups suffices here. Validate identities and breadth cutoffs
# explicitly before using this property.
versions <- dcast(selection,tp+mark+bin_id~definition,value.var="first")
changed <- versions[is.na(start) | is.na(interval) | start!=interval]
print(changed)
if (nrow(changed)) stop("Changed centers need their own pileup calculation")

# 39v2.2  Map every flanking position to at most one center per mark -------
# One megabase spacing leaves no overlap between ±200 kb windows. Each
# pair enters all breadths at and above the larger of its two rank groups.
window_key <- function(anchors,b) {
    rows <- anchors[rep(seq_len(nrow(anchors)),each=side)]
    rows[, displacement := rep(-radius:radius,nrow(anchors))]
    rows[, index := bin_id+displacement+1L]
    stopifnot(!anyDuplicated(rows$index),all(b$chrom[rows$index]==rows$chrom))
    z <- data.table(index=seq_len(nrow(b)),offset=NA_integer_,first=NA_integer_,source=NA_integer_)
    z[rows$index,`:=`(offset=rows$displacement+radius+1L,first=rows$first,source=rows$bin_id)]
    z
}
# Count all valid opportunities separately from the nonzero contacts.
# Orient each chromosome pair by name to match the source image axes.
offset_counts <- function(b,key,k) {
    use <- which(b$valid & key$first<=k)
    code <- key$offset[use] + side*(match(b$chrom[use],sort(autosomes))-1L)
    n <- matrix(tabulate(code,side*19L),nrow=side)
    cross <- outer(1:19,1:19,"<")*1
    n%*%cross%*%t(n)
}

# 39v2.3  Add observed over expected without materializing dense maps ----
accumulate <- function(name) {
    b <- data$maps[[name]]
    stage <- samples[id==name,age]
    expected <- readRDS(file.path(folder,paste0(name,"_expected.rds")))$trans
    selected <- selection[tp==stage & definition=="start"]
    labels <- unique(selected$mark)
    keys <- setNames(lapply(labels,function(m) window_key(selected[mark==m],b)),labels)
    values <- lapply(keys,function(x) numeric(side^2*length(breadth)))
    chrom <- match(b$chrom,sort(autosomes))
    file <- open_cooler(samples[id==name,map])
    on.exit(file$close())
    chunks <- map_chunks(file)
    for (i in seq_len(nrow(chunks))) {
        p <- pixel_chunk(file,chunks[i])
        trans <- which(b$valid[p$i] & b$valid[p$j] & chrom[p$i]!=chrom[p$j])
        a <- p$i[trans]
        z <- p$j[trans]
        swap <- chrom[a]>chrom[z]
        left <- a
        right <- z
        left[swap] <- z[swap]
        right[swap] <- a[swap]
        for (mark in labels) {
            tracker <- keys[[mark]]
            hit <- which(!is.na(tracker$first[left]) & !is.na(tracker$first[right]))
            u <- left[hit]
            v <- right[hit]
            include <- pmax.int(tracker$first[u],tracker$first[v])
            location <- tracker$offset[u] + side*(tracker$offset[v]-1L) + side^2*(include-1L)
            e <- expected[cbind(b$chromosome[u],b$chromosome[v])]
            value <- p$count[trans[hit]]*b$weight[u]*b$weight[v]/e
            values[[mark]] <- values[[mark]]+weighted_counts(location,value,length(values[[mark]]))
        }
        if (i%%50==0L) cat(name,"through",i,"of",nrow(chunks),"blocks\n")
    }
    results <- list()
    for (mark in labels) {
        total <- matrix(0,side,side)
        additions <- array(values[[mark]],c(side,side,length(breadth)))
        for (k in seq_along(breadth)) {
            total <- total+additions[,,k]
            possible <- offset_counts(b,keys[[mark]],k)
            observed <- total/pmax(1,possible)
            m <- mark
            count <- selected[mark==m & first<=k,.N]
            results[[length(results)+1L]] <- data.table(tp=stage,cond=samples[id==name,group],
                   mark,toppct=breadth[k],n_anchors=count,
                   row=as.vector(row(total))-radius-1L,column=as.vector(col(total))-radius-1L,
                   total=as.vector(total),pairs=as.vector(possible),mean_oe=as.vector(observed))
        }
    }
    table <- rbindlist(results)
    key_data <- rbindlist(keys,idcol="mark")[!is.na(first)]
    write_precise(key_data,file.path(folder,paste0(name,"_pileup_bins.tsv.gz")))
    write_precise(table,file.path(folder,paste0(name,"_pileups.tsv")))
    print(table[row==0 & column==0,.(tp,cond,mark,toppct,n_anchors,pairs,mean_oe)])
    cat("Saved",name,"17 by 17 pileups in",folder,"\n")
    TRUE
}
ids <- chosen_maps()
done <- parallel::mclapply(ids,accumulate,mc.cores=workers,mc.preschedule=FALSE)
for (i in seq_along(done)) if (!isTRUE(done[[i]])) stop("Failed map ",ids[i]," ",done[[i]])
