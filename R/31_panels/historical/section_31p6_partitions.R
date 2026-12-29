# 31_panels/historical/section_31p6_partitions.R
# When the targets tile the genome, how informative is a random overlap?
# Unit  an early compartment by feature table or one saturating target
# Inputs  31p4 directed counts and archived permutation moments
# Outputs  31_panels/historical/crosswise/{partitions.tsv,independence.tsv,
#          compartment_odds.tsv,saturation.tsv}
# Working directory  research/R. Rscript 31_panels/historical/section_31p6_partitions.R

source("31_panels/historical/crosswise_inputs.R")
cells <- fread(file.path(out,"statistics.tsv"))
comparison <- cells[archive=="July7"]
ab <- c("adult_Acpmt","adult_Bcpmt")
groups <- list(`A/B x PC`=c("PC_up","PC_down","PC_invariant"),
               `A/B x TAD`=c("TADs_up","TADs_down","TADs_invariant"))

# 31p6.1  Compute the null from fixed table margins for each partition ----
# Condition the domain calculation on overlaps with measured TADs. In
# both cases the numerator is the number of overlapping pairs of regions.
tables <- tests <- list()
for (description in names(groups)) {
    features <- groups[[description]]
    d <- comparison[source%in%features]
    observed <- xtabs(overlaps~target+source,data=d)[ab,features,drop=FALSE]
    N <- sum(observed)
    expected <- outer(rowSums(observed),colSums(observed))/N
    residual <- (observed-expected)/sqrt(expected)
    statistic <- sum(residual^2)
    df <- (nrow(observed)-1L)*(ncol(observed)-1L)
    table <- data.table(comparison=description,compartment=rep(ab,length(features)),
        target=rep(features,each=2L),observed=as.vector(observed),expected=as.vector(expected),
        log2OE=as.vector(log2(observed/expected)),residual=as.vector(residual))
    tables[[description]] <- table
    tests[[description]] <- data.table(comparison=description,chi2=statistic,df,
         cramers_v=sqrt(statistic/(N*(min(dim(observed))-1L))),p=pchisq(statistic,df,lower.tail=FALSE))
}
print(rbindlist(tables))
print(rbindlist(tests))
write_precise(rbindlist(tables),file.path(out,"partitions.tsv"))
write_precise(rbindlist(tests),file.path(out,"independence.tsv"))

# 31p6.2  Compare feature counts on A and B with available opportunities --
# The old odds compare overlap events to numbers of available target
# intervals. Count unique target bins too. Several features can hit the
# same bin, and treating all events as distinct can distort the odds.
features <- setdiff(unique(comparison$source),unlist(groups))
d <- readRDS(file.path(out,"panels.rds"))$July7
metrics <- lapply(features,function(name) {
    table <- comparison[source==name][match(ab,target)]
    n <- table$n_target
    hit <- table$overlaps
    once <- vapply(d$target[ab],function(x) sum(hits(x,d$query[[name]])),0)
    log_odds <- function(a) log2((a[1]/(n[1]-a[1]))/(a[2]/(n[2]-a[2])))
    data.table(feature=gsub("@",".",name,fixed=TRUE),A_hits=hit[1],B_hits=hit[2],A_total=n[1],B_total=n[2],
         log2_OR=log_odds(hit),log2_OE_A=log2(hit[1]/(n[1]*sum(hit)/sum(n))),
         unique_A=once[1],unique_B=once[2],unique_log2_OR=log_odds(once))
})
odds <- rbindlist(metrics)
print(odds)
write_precise(odds,file.path(out,"compartment_odds.tsv"))

# 31p6.3  Compare the archived target-size diagnostic with exact IDs -----
# The CSV headers changed @ to a dot. An exact self-match in the
# serialized set list is more reliable for leaving out a diagonal term.
history <- cells[archive%in%c("March","June","July6")]
history[, exported:=gsub("@",".",source,fixed=TRUE)]
scan <- history[,.(size=max(n_target),med_expOverTarget=median((mean/n_query)[exported!=target]),
             no_self=median((mean/n_query)[source!=target])),by=.(archive,set=target)]
scan[, `:=`(saturating=med_expOverTarget>.30,saturating_no_self=no_self>.30)]
print(scan[,.(flagged=sum(saturating),corrected=sum(saturating_no_self)),by=archive])
write_precise(scan,file.path(out,"saturation.tsv"))
