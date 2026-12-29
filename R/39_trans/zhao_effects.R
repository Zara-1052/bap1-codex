# 39_trans/zhao_effects.R
# Input is the vector of log2 ratios for each independent group.
# A two-group comparison and an age interaction share this estimator.
zhao_welch <- function(groups,signs) {
    stopifnot(length(groups)==length(signs),all(lengths(groups)>1L))
    means <- vapply(groups,mean,0)
    estimate <- sum(means*signs)
    terms <- vapply(groups,var,0)/lengths(groups)
    se <- sqrt(sum(terms))
    df <- sum(terms)^2/sum(terms^2/(lengths(groups)-1L))
    half <- qt(.975,df)*se
    pct <- function(x) 100*(2^x-1)
    data.table(log2_diff=estimate,se,df,pct=pct(estimate),pct_lo=pct(estimate-half),pct_hi=pct(estimate+half))
}
# Design groups are never matched by M number between genotypes or ages.
zhao_groups <- function(x,sample) {
    group <- sub("_M[123]$","",sample)
    cells <- c("P13_ctrl","P13_mut","adult_ctrl","adult_mut")
    stopifnot(!anyDuplicated(sample),all(group %in% cells))
    split(x,factor(group,levels=cells))
}
allocation_effects <- function(first,second) {
    all <- c(first,second)
    picks <- combn(seq_along(all),length(second))
    diff <- apply(picks,2,function(i) mean(all[i])-mean(all[-i]))
    data.table(mutant=apply(picks,2,paste,collapse=","),log2_difference=diff,
               extreme=abs(diff)>=abs(mean(second)-mean(first))-1e-12)
}
mouse_contrasts <- function(groups,allocate=TRUE) {
    pairs <- list("P13 mut vs ctrl"=c(1,2),"adult mut vs ctrl"=c(3,4),
                  "ctrl adult vs P13"=c(1,3),"mut adult vs P13"=c(2,4))
    rows <- list()
    for (name in names(pairs)) {
        g <- groups[pairs[[name]]]
        values <- zhao_welch(g,c(-1,1))
        values[,gm_before := 2^mean(g[[1L]])]
        values[,gm_after := 2^mean(g[[2L]])]
        if (allocate && grepl("mut vs ctrl",name,fixed=TRUE)) {
            p <- allocation_effects(g[[1]],g[[2]])
            values[,allocation_p := mean(p$extreme)]
            values[,alloc := paste0(sum(p$extreme),"/",nrow(p))]
        }
        rows[[name]] <- values
    }
    rows$interaction <- zhao_welch(groups,c(1,-1,-1,1))
    rbindlist(rows,fill=TRUE,idcol="contrast")
}
