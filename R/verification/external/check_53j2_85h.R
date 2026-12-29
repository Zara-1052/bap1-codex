# Rscript verification/external/check_53j2_85h.R
# Two extensions of the recorded comparisons. The strict endpoint
# decision is exact. Reconstructing a mean after a boundary exchange
# allows 1e-12 point for summation of more than 1,000 responses.
source("shared/precision.R")
genes <- "53_sequence/tables"
windows <- "85_window_prediction/tables"
effects <- read.delim(file.path(genes,"gene_end_estimates.tsv.gz"))
membership <- read.delim(file.path(genes,"gene_end_windows.tsv.gz"))
reported <- read.delim(file.path(genes,"gene_end_summary.tsv.gz"))
classify <- function(lo,hi) ifelse(hi<0,-1L,ifelse(lo>0,1L,0L))
direction <- sign(effects$value_old)!=sign(effects$value_new)
genomic <- with(effects,classify(lo_old,hi_old)!=classify(lo_new,hi_new))
pairs <- with(effects,classify(pool_lo_old,pool_hi_old)!=classify(pool_lo_new,pool_hi_new))
stopifnot(identical(direction,effects$sign_change),identical(genomic,effects$interval_change),
          identical(pairs,effects$pool_change),sum(reported$estimates)==nrow(effects),
          sum(reported$intervals)==sum(genomic),sum(reported$pairs)==sum(pairs),
          sum(reported$signs)==sum(direction))
print(data.frame(members_changed=nrow(membership),estimates=nrow(effects),direction=sum(direction),
    chromosomes=sum(genomic),pools=sum(pairs),largest=max(abs(effects$value_old-effects$value_new))))

# Compute each attainable extreme directly as a choice between including
# and excluding a window. A state at k holds bounds on the sum for k
# chosen members. No sorting of the observed outcomes is needed.
bounds <- read.delim(file.path(windows,"tied_bounds.tsv"))
ties <- read.delim(file.path(windows,"tied_windows.tsv"))
key <- c("screen","test_sex","outcome","population","model","side")
index <- function(x) do.call(paste,x[key])
bound_one <- function(i) {
    x <- bounds[i,]
    tied <- ties[index(ties)==index(x),]
    stopifnot(nrow(tied)==x$tied,sum(tied$chosen)==x$take,!anyDuplicated(tied$site))
    n <- x$take
    lo <- c(0,rep(Inf,n))
    hi <- c(0,rep(-Inf,n))
    from <- seq_len(n)
    for (value in tied$response) {
        lo[from+1L] <- pmin(lo[from+1L],lo[from]+value)
        hi[from+1L] <- pmax(hi[from+1L],hi[from]+value)
    }
    fixed <- x$original-sum(tied$response[tied$chosen])/x$tail_n
    lower <- fixed+lo[n+1L]/x$tail_n
    upper <- fixed+hi[n+1L]/x$tail_n
    event <- if(x$side=="low") tied$response< -5 else tied$response>5
    remaining <- x$original_events-sum(event[tied$chosen])
    least <- remaining+max(0,n-sum(!event))
    most <- remaining+min(n,sum(event))
    stopifnot(least==x$min_events,most==x$max_events)
    data.frame(x[key],tied=x$tied,taken=n,choices=choose(x$tied,n),
        lower,upper,least,most,delta_lo=lower-x$min_mean,delta_hi=upper-x$max_mean)
}
checks <- do.call(rbind,lapply(seq_len(nrow(bounds)),bound_one))
maximum <- max(abs(c(checks$delta_lo,checks$delta_hi)))
print(data.frame(boundaries=nrow(checks),events_can_change=sum(checks$most!=checks$least),
    largest=max(checks$upper-checks$lower),max_error=maximum))
stopifnot(maximum<=1e-12)
write_precise(checks,"verification/external/85h_exchange.tsv")
