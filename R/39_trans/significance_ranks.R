# 39_trans/significance_ranks.R
# For a fixed k and N, the tail for k or more successes increases
# monotonically with the prior. Use the inverse beta CDF as a fast
# screen. Compute the original bdtrc tail at every possible survivor.
# Keep extra values at the boundary and check the first excluded
# probability per count. Larger counts bypass the screen.
tail_screen <- function(depth,limit,maximum = 64L) {
    count <- seq_len(maximum)
    prior <- qbeta(limit,count,depth-count+1)*(1+1e-5)
    stopifnot(all(contact_tail(count,depth,prior) > limit))
    prior
}
small_tails <- function(count,depth,prior,screen) {
    use <- which(count > length(screen) | prior <= screen[count])
    contact_tail(count[use],depth,prior[use])
}

# The installed ascending rule stays at one after first reaching it.
# For any call threshold below one, an omitted upper tail is harmless
# once an included ordered value has already reached that threshold.
# Thus large maps need only the exact sorted lower tail. Include cis
# p-values when requested, then find the first rank of each queried p.
ordered_adjustment <- function(trans,cis,tests,queries,offset = 0,through = 1) {
    all <- c(trans,cis)
    stopifnot(all(is.finite(all)),all(all>=0))
    order <- order(all,method = "radix")
    p <- all[order]
    rank <- seq_along(p)
    q <- cummax(pmin(1,p*tests/(rank+offset)))
    if (!length(q) || tail(q,1L)<through) stop("Incomplete upper tail for adjustment")
    observed <- findInterval(queries,p,left.open = TRUE)+1L
    estimate <- c(q,1)[observed]
    k <- sum(q<.001)
    called <- order[seq_len(k)]
    selected <- called[called<=length(trans)]
    list(q = estimate, total = k, inter = length(selected), total05 = sum(q<.05),
         threshold = if (length(selected)) max(trans[selected]) else 0,
         sorted_max = max(q), prefix = length(p),
         last_p = if (k) p[k] else NA_real_, first_fail = p[k+1L])
}

# Test the earlier full-memory and reduced-memory ranking routines.
# Both versions evaluate the same ordered product, including exact ties.
rank_trial <- function(p,tests,extra,offset,block = 7L) {
    x <- c(p,extra)
    index <- order(x,method = "radix")
    sorted <- x[index]
    full <- grouped_adjustment(x,rep(1,length(x)),tests,offset)
    for (start in seq.int(1L,length(x),by = block)) {
        i <- start:min(length(x),start+block-1L)
        sorted[i] <- ifelse(sorted[i] == 1, 1, pmin(1,sorted[i]*tests/(i+offset)))
    }
    n <- sum(cummax(sorted)<.001)
    lean <- logical(length(x))
    lean[index[seq_len(n)]] <- TRUE
    i <- seq_along(p)
    data.table(n = length(i),extra = length(extra),offset,tests,full = sum(full[i] < .001),
               lean = sum(lean[i]),changed = sum(lean[i] != (full[i]<.001)))
}
