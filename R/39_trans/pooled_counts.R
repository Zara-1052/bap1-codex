# 39_trans/pooled_counts.R
# Expected balanced contacts at a pair of 100 kb bins use all eligible
# cross-chromosome pairs in the same two chromosomes, including zeroes.
# i and j are zero-based global Cooler IDs, independent of genome order.
pixel_enrichment <- function(i,j,count,b,reference) {
    expected <- matrix(NA_real_,19L,19L)
    expected[cbind(reference$a,reference$c)] <- reference$expected
    expected[cbind(reference$c,reference$a)] <- reference$expected
    a <- i+1L
    z <- j+1L
    background <- expected[cbind(b$chromosome[a],b$chromosome[z])]
    count*b$weight[a]*b$weight[z]/background
}
pooled_values <- function(x,maps,totals) {
    x[, pooled := c_ctrl+c_mut]
    x[, oe_ctrl := pixel_enrichment(i,j,c_ctrl,maps$adult_ctrl,totals[id=="adult_ctrl"])]
    x[, oe_mut := pixel_enrichment(i,j,c_mut,maps$adult_mut,totals[id=="adult_mut"])]
    x[, valid := is.finite(oe_ctrl) & is.finite(oe_mut)]
    x[, log2 := pmin(2,pmax(-2,log2(pmax(oe_mut,.001)/pmax(oe_ctrl,.001))))]
    x
}
summary_values <- function(x) {
    data.table(n=nrow(x),weakened=sum(x$log2<0),strengthened=sum(x$log2>0),
            frac_weakened=mean(x$log2<0),median_log2=median(x$log2),
            log2_sum_OE=log2(sum(x$oe_mut)/sum(x$oe_ctrl)),
            raw_share_ctrl=sum(x$c_ctrl)/sum(x$pooled))
}
