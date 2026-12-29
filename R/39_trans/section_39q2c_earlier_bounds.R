# 39_trans/section_39q2c_earlier_bounds.R
# What was lost when the first P13 runs stopped before the wider bias check?
# Unit  a P13 trans pixel with finite weights in both bins
# Inputs  39p3 merged P13 counts, 39p4 family size and 39q1 unscaled calls
# Outputs  39_trans/tables/normalized/early_{wide_calls.tsv.gz,wide_summary.tsv}
# Working directory  research/R. Rscript 39_trans/section_39q2c_earlier_bounds.R

source("39_trans/maps.R")
source("39_trans/significance.R")
source("39_trans/significance_ranks.R")
folder <- file.path(out,"normalized")
sets <- fread(file.path(out,"possible_pairs.tsv"))[version == "raw"]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 39q2c.1  Repeat only the earlier unconstrained P13 comparison -----------
# The completed fast path used the default [0.5, 2] in both P13 samples.
# An earlier control attempt recorded the [0.1, 10] result before failure.
# Rebuild that test and the same comparison in the mutant separately.
wide_fit <- function(name) {
    d <- readRDS(file.path(out,"prepared",paste0(name,".rds")))
    b <- d$bins
    x <- samples[id==name]
    f <- sets[id==name]
    positive <- b$autosome & b$finite
    keep <- positive & between(b$normalized,.1,10)
    bias <- ifelse(keep,b$normalized,-1)
    h <- open_cooler(x$path)
    on.exit(h$close())
    chunks <- map_chunks(h)
    total <- d$summary$raw_count
    rate <- 1/d$summary$raw_trans
    screen <- tail_screen(total,.003)
    observed <- vector("list",nrow(chunks))
    for (i in seq_len(nrow(chunks))) {
        p <- pixel_chunk(h,chunks[i])
        left <- p$i
        right <- p$j
        valid <- positive[left] & positive[right] & b$chrom[left]!=b$chrom[right]
        both <- which(valid & bias[left]*bias[right]>0)
        product <- bias[left[both]]*bias[right[both]]
        observed[[i]] <- small_tails(p$count[both],total,rate*product,screen)
    }
    pairs <- fread(file.path(out,"raw_fit",paste0(name,"_candidates.tsv.gz")))[revised==TRUE]
    u <- pairs$bin1+1L
    v <- pairs$bin2+1L
    product <- bias[u]*bias[v]
    accept <- which(positive[u] & positive[v] & product>0)
    p <- rep(1,nrow(pairs))
    p[accept] <- contact_tail(pairs$count[accept],total,rate*product[accept])
    test <- ordered_adjustment(unlist(observed),numeric(),f$tests,p,through=.001)
    calls <- pairs[,.(id=name,chr1,mid1,chr2,mid2,count,earlier=anchor_finite_only)]
    calls[, `:=`(wide = test$q<.001,p_wide = p)]
    result <- calls[,.(id=name,genome=test$inter,anchor=sum(wide),retained=sum(wide & earlier),
                      outside=sum(positive & !keep))]
    list(summary=result,calls=calls)
}
fits <- parallel::mclapply(c("P13_ctrl","P13_mut"),wide_fit,mc.cores=workers)
stopifnot(all(vapply(fits,is.list,TRUE)))
summary <- rbindlist(lapply(fits,"[[","summary"))
print(summary)
write_precise(summary,file.path(folder,"early_wide_summary.tsv"))
write_precise(rbindlist(lapply(fits,"[[","calls")),file.path(folder,"early_wide_calls.tsv.gz"))
cat("Saved both P13 wide-bound comparisons in",folder,"\n")
