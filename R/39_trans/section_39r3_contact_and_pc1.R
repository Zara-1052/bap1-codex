# 39_trans/section_39r3_contact_and_pc1.R
# Do weakened trans contacts also shift toward compartment B?
# Unit  an age or genotype comparison of one normalized 3 by 3 contact
# Inputs  39q4 genotype calls and 39r2 full-depth contact and PC1 measurements
# Outputs  39_trans/tables/{pc1_contrasts.tsv.gz,pc1_selections.tsv.gz,
#          contact_summary.tsv,pc1_mask.tsv,pc1_plot.tsv.gz}
# Working directory  research/R. Rscript 39_trans/section_39r3_contact_and_pc1.R

source("39_trans/maps.R")
calls <- fread(file.path(out,"network_calls.tsv.gz"))
measurements <- fread(file.path(out,"observations.tsv.gz"))
keys <- c("bin1","bin2")
policies <- unique(calls$policy)

# 39r3.1  Identify the same pair once in each map -------------------------
# Sorting by chromosome name matches the historical query orientation.
# Use the two midpoints for the reported artifact mask, including both
# limits. The later chr8 exclusion remains a separate sensitivity.
pairs <- measurements[id=="adult_ctrl",.(bin1,bin2,c1,b1,c2,b2)]
pairs[, pair := seq_len(.N)]
stopifnot(!anyDuplicated(pairs,by=keys))
calls[, pair := pairs[calls,on=keys,which=TRUE]]
stopifnot(!anyNA(calls$pair))
masked <- function(chrom,mid,extended=FALSE) {
    chr6 <- chrom=="chr6" & between(mid,64725000L,64735000L)
    cre <- chrom=="chr8" & between(mid,49660000L,49835000L)
    chr8 <- chrom=="chr8" & between(mid,30000000L,if (extended) 72000000L else 43000000L)
    chr6 | cre | chr8
}
pairs[, `:=`(excluded = masked(c1,b1*100000L+50000L) | masked(c2,b2*100000L+50000L),
    extended = masked(c1,b1*100000L+50000L,TRUE) | masked(c2,b2*100000L+50000L,TRUE))]
print(pairs[, .N,by=.(excluded,extended)])
write_precise(pairs,file.path(out,"pc1_mask.tsv"))

# 39r3.2  Calculate age first, then each genotype change -----------------
# Positive ΔPC1 moves toward A. Positive ΔO/E is a larger ratio of
# balanced contact to chromosome-pair expectation. The two quantities
# have different units. A zero on either side prevents a finite log ratio.
measurements[, pair := pairs[measurements,on=keys,which=TRUE]]
setorder(measurements,id,pair)
change <- function(new,old,color) {
    x <- measurements[id==new]
    y <- measurements[id==old]
    z <- measurements[id==color]
    stopifnot(identical(x$pair,pairs$pair),identical(y$pair,x$pair),identical(z$pair,x$pair))
    d <- cbind(pairs,oe_new=x$mean_oe,oe_old=y$mean_oe,pc_new=x$pc1,pc_old=y$pc1,colPC1=z$pc1)
    d[, `:=`(dPC1=pc_new-pc_old,dOE=log2(oe_new/oe_old))]
    d[, finite := is.finite(dPC1) & is.finite(dOE) & is.finite(colPC1)]
    d
}
age <- change("adult_ctrl","P13_ctrl","adult_ctrl")
print(age[1:3,.(c1,b1,c2,b2,oe_new,oe_old,pc_new,pc_old,dPC1,dOE)])
contrasts <- list(dev=age,
        adult=change("adult_mut","adult_ctrl","adult_ctrl"),
        P13=change("P13_mut","P13_ctrl","P13_ctrl"))
write_precise(rbindlist(contrasts,idcol="tp"),file.path(out,"pc1_contrasts.tsv.gz"))

# 39r3.3  Split age and genotype unions by which sample group selected ---
# A control-selected pair can be unusually high in those same controls.
# Selection in the other genotype or age avoids reusing that noise but
# also changes the set of measured pairs.
define_selections <- function(edges) {
    ids <- function(name) edges[id==name,pair]
    adult <- ids("adult_ctrl")
    early <- ids("P13_ctrl")
    tests <- list(dev_ctrl_union=union(adult,early),dev_P13only=setdiff(early,adult),
          dev_adultonly=setdiff(adult,early),dev_both=intersect(adult,early),
          dev_selected_in_mutants=union(ids("adult_mut"),ids("P13_mut")))
    for (stage in c("adult","P13")) {
        ctrl <- ids(paste0(stage,"_ctrl"))
        mut <- ids(paste0(stage,"_mut"))
        other <- if (stage=="adult") "P13" else "adult"
        selection <- list(union=union(ctrl,mut),ctrlonly=setdiff(ctrl,mut),mutonly=setdiff(mut,ctrl),
                          both=intersect(ctrl,mut))
        selection[[paste0("selected_at_",other)]] <- edges[age==other,unique(pair)]
        names(selection) <- paste(stage,"geno",names(selection),sep="_")
        tests <- c(tests,selection)
    }
    rbindlist(lapply(names(tests),function(name) data.table(test=name,tp=sub("_.*","",name),
                                            pair=sort(unique(tests[[name]])))))
}
selection <- rbindlist(lapply(policies,function(version) {
    set <- define_selections(calls[policy==version])
    set[, policy:=version]
}),use.names=TRUE)
selection[, `:=`(excluded=pairs$excluded[pair],extended=pairs$extended[pair])]
write_precise(selection,file.path(out,"pc1_selections.tsv.gz"))

# 39r3.4  Rank the two changes within the exact same finite rows ----------
# The two-sided p-value uses the source's large-sample t approximation.
# Nearby pairs share anchors, which limits interpretation of these ranks.
rank_test <- function(a,b) {
    if (length(a)<3L) return(c(NA_real_,NA_real_))
    rho <- cor(rank(a,ties.method="average"),rank(b,ties.method="average"))
    df <- length(a)-2L
    score <- rho*sqrt(df/((1-rho)*(1+rho)))
    c(rho,2*pt(-abs(score),df))
}
effects <- plot_data <- list()
for (mask in c("excluded","extended")) {
    for (period in names(contrasts)) {
        keep <- selection[tp==period & get(mask)==FALSE]
        values <- contrasts[[period]]
        scored <- cbind(keep,values[keep$pair,.(dOE,dPC1,colPC1,finite)])
        summary <- scored[,{
            change <- dOE[finite]
            compartment <- dPC1[finite]
            color <- colPC1[finite]
            association <- rank_test(change,compartment)
            reference <- rank_test(change,color)
            limit <- max(abs(quantile(color,c(.02,.98),names=FALSE)))
            list(n_pairs=.N,n_finite=length(change),median_dOE=median(change),
                 frac_negative=mean(change<0),rho_dOE_dPC1=association[1],p=association[2],
                 rho_control=reference[1],p_control=reference[2],color_limit=limit)
        },by=.(policy,test,tp)]
        summary[, `:=`(mask=mask,set=paste(policy,test,sep="_"),kind=ifelse(tp=="dev","dev","geno"))]
        key <- paste(mask,period,sep="_")
        effects[[key]] <- summary
        if (mask=="excluded") {
            pl <- scored[finite==TRUE & grepl("_union$",test)]
            pl[, limit := summary[pl,on=.(policy,test),color_limit]]
            plot_data[[key]] <- pl
        }
    }
}
summary <- rbindlist(effects)
print(summary[mask=="excluded" & grepl("_union$",test),
                .(policy,test,n_pairs,n_finite,median_dOE,frac_negative,rho_dOE_dPC1)])
write_precise(summary,file.path(out,"contact_summary.tsv"))
write_precise(rbindlist(plot_data),file.path(out,"pc1_plot.tsv.gz"))
cat("Saved",nrow(summary),"masked contact comparisons in",out,"\n")
