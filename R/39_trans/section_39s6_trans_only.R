# 39_trans/section_39s6_trans_only.R
# Did the separate 250 kb Hox analysis have the 100 kb bias problem?
# Unit  one autosomal trans pixel with at least two observed contacts
# Inputs  four 250 kb Coolers plus 39p3 reconstructed 100 kb preparations
# Outputs  39_trans/tables/{fit_settings.tsv,coarse_inputs/{id}.rds}
# Working directory  research/R. Rscript 39_trans/section_39s6_trans_only.R

source("39_trans/maps.R")
source("39_trans/significance.R")
source("39_trans/significance_ranks.R")
folder <- file.path(out,"coarse_inputs")
dir.create(folder,showWarnings=FALSE)
resolution <- 250000L
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
samples[, coarse := sub("_100kb.cool","_250kb.cool",path,fixed=TRUE)]

# 39s6.1  Reproduce the bias diagnostics reported in each FitHiC log -------
# mquantiles uses alpha = beta = 0.4. The reader excludes written values
# of exactly one from these quantiles but includes them when testing bounds.
bias_quantiles <- function(value) {
    x <- sort(value[value!=1])
    p <- c(.05,.5,.95)
    rank <- length(x)*p + .4 + .2*p
    k <- floor(rank)
    fraction <- rank-k
    x[k]*(1-fraction) + x[k+1L]*fraction
}
diagnose <- function(run,record,values,limits,inter_n,inter_total,cis_n=0,cis_total=0) {
    q <- bias_quantiles(values)
    data.table(run,timepoint=record$age,cond=record$group,
         intra_pairs=cis_n,intra_sum=cis_total,inter_pairs=inter_n,inter_sum=inter_total,
         interChrProb=1/inter_n,bias_q05=q[1],bias_q50=q[2],bias_q95=q[3],
         loci_total=length(values),loci_discarded=sum(values<limits[1] | values>limits[2]),
         trans_fraction=inter_total/(inter_total+cis_total),mean_count_per_nonzero_inter_pair=inter_total/inter_n)
}

# 39s6.2  Pass only the retained count-two trans pixels to the caller ------
# This comparison changes the bin width, bias limits and test family.
# The baseline probability is conditional on exceeding the count filter.
fit_coarse <- function(name) {
    record <- samples[id==name]
    h <- open_cooler(record$coarse)
    on.exit(h$close())
    b <- map_bins(h,resolution)
    inverse <- 1/b$weight
    valid <- b$autosome & is.finite(inverse)
    normalized <- inverse/mean(inverse[valid])
    b[, bias := as.numeric(sprintf("%.4f",ifelse(is.finite(normalized),normalized,1)))]
    chunks <- map_chunks(h)
    counts <- vector("list",nrow(chunks))
    marginal <- numeric(nrow(b))
    for (i in seq_len(nrow(chunks))) {
        p <- pixel_chunk(h,chunks[i])
        keep <- which(b$autosome[p$i] & b$autosome[p$j] & p$count>=2L &
                      b$chromosome[p$i]!=b$chromosome[p$j])
        u <- p$i[keep]
        v <- p$j[keep]
        k <- p$count[keep]
        marginal <- marginal + weighted_counts(u,k,nrow(b)) + weighted_counts(v,k,nrow(b))
        counts[[i]] <- data.table(i=u,j=v,count=k)
    }
    b[, `:=`(coverage=marginal,flag=as.integer(marginal>0 & is.finite(weight)))]
    d <- rbindlist(counts)
    n <- nrow(d)
    total <- sum(d$count)
    summary <- diagnose("S9_250kb",record,b[autosome==TRUE,bias],c(.1,10),n,total)
    stopifnot(summary$loci_discarded==0L,sum(marginal)==2*total)

    # 39s6.3  Keep the observed trans multiplicity for interOnly ----------
    # The complete running-max calculation saturates above q = 0.05.
    # A tail above 0.06 cannot be called because rank is at most n.
    screen <- tail_screen(total,.06)
    prior <- (1/n)*(b$bias[d$i]*b$bias[d$j])
    index <- which(d$count>length(screen) | prior<=screen[d$count])
    test <- contact_tail(d$count[index],total,prior[index])
    q <- grouped_adjustment(test,rep.int(1L,length(test)),n)
    stopifnot(max(q)>.05)
    selected <- which(printed_tail(q)<.05)
    hits <- d[index[selected]]
    hits[, `:=`(p=test[selected],adjusted=q[selected])]
    cat(name,"eligible trans cells",n,"calls",nrow(hits),"\n")
    # Preserve a count fingerprint for every chromosome combination.
    # Orient pairs by numerical chromosome irrespective of store order.
    d[, `:=`(arm1=pmin(b$chromosome[i],b$chromosome[j]),arm2=pmax(b$chromosome[i],b$chromosome[j]))]
    support <- d[, .(n=.N,contacts=sum(count)),by=.(arm1,arm2)]
    saveRDS(list(bins=b,hits=hits,by_chr=support,summary=summary),file.path(folder,paste0(name,".rds")))
    summary
}
ids <- chosen_maps()
coarse <- parallel::mclapply(ids,fit_coarse,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(coarse,is.data.frame,TRUE))
if (length(bad)) stop("Failed map ",ids[bad[1L]]," ",coarse[[bad[1L]]])
if (length(ids)==nrow(samples)) {
    values <- list()
    for (name in ids) {
        x <- readRDS(file.path(out,"prepared",paste0(name,".rds")))
        d <- x$summary
        b <- x$bins
        record <- samples[id==name]
        values[[paste0(name,"_raw")]] <- diagnose("fig7_100kb",record,b[autosome==TRUE,raw_bias_written],
                        c(.5,2),d$raw_trans,d$raw_count,d$raw_pairs-d$raw_trans,x$distances[version=="raw",sum(contacts)])
        values[[paste0(name,"_matched")]] <- diagnose("matched_100kb",record,b[kept==TRUE,matched_bias_written],
                        c(.5,2),d$inter_pairs,d$inter_sum,d$pairs-d$inter_pairs,d$intra_sum)
    }
    summary <- rbindlist(c(values,coarse))
    print(summary[,.(run,timepoint,cond,inter_pairs,bias_q50,loci_discarded)])
    write_precise(summary,file.path(out,"fit_settings.tsv"))
    cat("Saved the 12 FitHiC input summaries in",out,"\n")
}
