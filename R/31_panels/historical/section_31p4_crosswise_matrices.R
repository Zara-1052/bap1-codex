# 31_panels/historical/section_31p4_crosswise_matrices.R
# Which region set was permuted, and do the plotted rows retain that direction?
# Unit  one archived source-by-target cell and its paired transpose
# Inputs  31p1 direct counts, 65s2 reconstructed archive counts and recorded null moments
# Outputs  31_panels/historical/crosswise/{statistics.tsv,matrices.rds,
#          ordering.tsv,orders.tsv,orientation_effects.tsv}
# Working directory  research/R. Rscript 31_panels/historical/section_31p4_crosswise_matrices.R

source("31_panels/historical/crosswise_inputs.R")
source("31_panels/historical/crosswise_scores.R")
recorded <- fread(file.path(out,"recorded.tsv"))
direct <- fread(file.path(out,"direct_counts.tsv"))
earlier <- fread(file.path(rna,"earlier_recount.tsv"))
old <- earlier[origin=="stored" | archive=="March"]
setnames(old,"any_hit","once")
actual <- rbind(direct,old[,setdiff(names(old),"origin"),with=FALSE])
keys <- c("archive","source","target")
stopifnot(!anyDuplicated(actual,by=keys))
d <- recorded[,.(archive,source,target,n_query,n_target,original=overlaps,mean,sd,p)]
d[, `:=`(remeasured=actual[d,on=keys,overlaps],once=actual[d,on=keys,once])]
d[, supplied := is.na(remeasured)]
d[, overlaps := fifelse(supplied,original,remeasured)]
print(d[,.(cells=.N,direct=sum(!supplied),different=sum(original!=overlaps)),by=archive])
stopifnot(all(d[supplied==TRUE,archive]=="March"))

# 31p4.1  The matrix uses a z-score divided by the square root of n ------
# The package rounded z first. Its per-source BH values were rounded
# again to four places. The runner then called these Pvalue and applied
# another BH over all matrix entries. Preserve the unrounded p separately.
d[, standardized := round((overlaps-mean)/sd,4L)]
d[, normalized := standardized/sqrt(n_query)]
d[, Pvalue := round(p.adjust(p,"BH"),4L),by=.(archive,source)]
d[, `:=`(Padj=p.adjust(Pvalue,"BH"),raw_global=p.adjust(p,"BH")),by=archive]
d[, log2_ratio := overlap_ratio(overlaps,mean)]

# 31p4.2  Restore the displayed row and column names explicitly ----------
# On a square panel the row name exists among the permuted sets too.
# The export chose the other direction for log2OE_perm while drawing
# the association and P from the original column. Align the ratio with
# the actual randomization as a separate correction.
reverse <- d[,.(archive,source=target,target=source,opposite=log2_ratio)]
d[, alternate := reverse[d,on=keys,opposite]]
d[, log2OE_perm := fifelse(is.na(alternate),log2_ratio,alternate)]
d[, `:=`(QuerySet=target,TargetSet=source,Association_Zscore=normalized,
        reversed=abs(log2_ratio-log2OE_perm)>1e-12,switched=sign(log2_ratio)!=sign(log2OE_perm),
        call_changed=(Padj<.05)!=(raw_global<.05))]
print(d[switched==TRUE][1:3,.(archive,source,target,log2OE_perm,log2_ratio)])
write_precise(d,file.path(out,"statistics.tsv"))
changes <- d[,.(cells=.N,direct=sum(!supplied),changed=sum(reversed),signs=sum(switched),
                 original_calls=sum(Padj<.05),raw_once_calls=sum(raw_global<.05),
                 decision_changes=sum(call_changed)),by=archive]
print(changes)
write_precise(changes,file.path(out,"orientation_effects.tsv"))

# 31p4.3  Compare seven linkages against the observed Euclidean distances -
# The package picks the dendrogram with the largest cophenetic
# correlation. When there are only two observations it cannot compare
# methods. The later plotting fallback leaves that dimension unordered.
matrices <- fits <- listings <- list()
for (run in unique(d$archive)) {
    result <- matrix_rows(d[archive==run])
    matrices[[run]] <- result
    fits[[run]] <- rbindlist(list(rows=result$rows$method,columns=result$columns$method),idcol="axis")
    listings[[run]] <- rbindlist(list(rows=data.table(name=result$axis1,position=seq_along(result$axis1)),
                             columns=data.table(name=result$axis2,position=seq_along(result$axis2))),idcol="axis")
}
write_precise(rbindlist(fits,idcol="archive"),file.path(out,"ordering.tsv"))
write_precise(rbindlist(listings,idcol="archive"),file.path(out,"orders.tsv"))
saveRDS(matrices,file.path(out,"matrices.rds"))
cat("Saved association matrices, correlations and all linkage comparisons in",out,"\n")
