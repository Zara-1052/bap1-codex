# 94_scale_review/section_94n07_class_shares.R
# Which classes lose library share, and which comparisons cancel a library-wide shift?
# Unit    One adult library, then one mutant minus control log2 difference per date.
# Inputs  22e counts, 92o restored workbook starts, four versions of the same labels.
# Outputs 94_scale_review/tables/{class_libraries.tsv,share_changes.tsv,
#         reference_changes.tsv,within_library.tsv,quiet_context.tsv}.
# From research/R run
# Rscript 94_scale_review/section_94n07_class_shares.R

source("94_scale_review/scale_inputs.R")
libraries <- read_scale("libraries.tsv")
dates <- sort(unique(libraries$collection_date))
paths <- c(historical=file.path(ub,"historical"),readable=ub,
           workbook_start=file.path(alternate,"historical"),both=alternate)
fields <- c(ov_up="DiffBind-gained peaks",active="Control active sites",
    me3_only="Control H3K27me3-only domains",ov_down="DiffBind-lost peaks",
    quiet="Quiet chromatin (all)")

# 1. The control classes partition the readable genome. The gain and
# loss calls are overlapping labels, so their numerators must not be
# added to the class total. Separate both earlier definitions of the
# overlay numerator from the versions restricted to readable labels.
library_counts <- function(version) {
  x <- read_scale("library_shares.tsv",paths[[version]])
  d <- x[x$mark==assay,]
  d <- d[match(libraries$run_accession,d$srr),]
  stopifnot(identical(d$public_name,libraries$public_name),
            identical(d$date,libraries$collection_date),identical(d$genotype,libraries$genotype),
            all(d$readable_total==libraries$readable_total))
  d$n_quiet <- d$n_quiet_inter+d$n_quiet_genic
  do.call(rbind,lapply(names(fields),function(field)
    data.frame(version,name=fields[[field]],field,library=d$public_name,
       date=d$date,genotype=d$genotype,n=d[[paste0("n_",field)]],N=d$readable_total)))
}
measure <- do.call(rbind,lapply(names(paths),library_counts))
measure$share <- measure$n/measure$N
stopifnot(all(measure$share>0 & measure$share<=1))
domain <- subset(measure,version=="both" & field=="me3_only")
print(domain[c("library","date","genotype","n","N","share")])
save_scale(measure,"class_libraries.tsv")

# 2. The gain and loss labels depend on the test definition.
# Compute the mutation effect at each date using independent library
# fractions. Never combine the two later collections into twice the weight.
change <- function(d) {
  x <- log2(d$share)
  mut <- d$genotype=="mut"
  stopifnot(any(mut),any(!mut))
  mean(x[mut])-mean(x[!mut])
}
first <- domain[domain$date==dates[1],]
cat("First date domain change",change(first),"log2\n")
effects <- list()
for (v in names(paths)) for (f in names(fields)) {
  d <- measure[measure$version==v & measure$field==f,]
  by_date <- vapply(dates,function(date) change(d[d$date==date,]),numeric(1))
  effects[[paste(v,f)]] <- data.frame(version=v,name=fields[[f]],field=f,date=dates,
        share=as.numeric(by_date),mean_share=mean(by_date),break_even=-mean(by_date))
}
results <- do.call(rbind,effects)
anchor <- subset(results,version=="historical")
i <- match(paste(results$field,results$date),paste(anchor$field,anchor$date))
stopifnot(!anyNA(i))
results$difference <- results$share-anchor$share[i]
results$changed_sign <- sign(results$share)!=sign(anchor$share[i])
averages <- unique(results[c("version","name","field","mean_share","break_even")])
print(averages,row.names=FALSE)
save_scale(results,"share_changes.tsv")
save_scale(averages,"reference_changes.tsv")

# 3. For contrasts made inside each library, the total cancels.
# Keep the date-level log ratio between domains and quiet background
# separate from the comparison between gained and lost peaks.
library_ratios <- list()
pairs <- list(c("active","quiet"),c("me3_only","quiet"),c("ov_up","me3_only"),c("ov_up","ov_down"))
for (v in names(paths)) for (pair in pairs) {
  a <- subset(measure,version==v & field==pair[1])
  b <- subset(measure,version==v & field==pair[2])
  stopifnot(identical(a$library,b$library))
  a$share <- a$n/b$n
  id <- paste(v,pair[1],pair[2])
  library_ratios[[id]] <- data.frame(version=v,numerator=pair[1],denominator=pair[2],
        date=dates,delta=vapply(dates,function(date) change(a[a$date==date,]),numeric(1)))
}
ratios <- do.call(rbind,library_ratios)
print(aggregate(delta~version+numerator+denominator,ratios,mean))
save_scale(ratios,"within_library.tsv")

# 4. Distinguish the amount of quiet territory from the share of
# observed fragments there. A control-library mean weights libraries
# equally, whereas the pooled fraction weights by recovered reads.
territory <- subset(read_scale("territory.tsv",ub),cls!="unreadable")
control <- subset(measure,version=="both" & field=="quiet" & genotype=="ctrl")
context <- data.frame(readable_50bp=sum(territory$bins),
   quiet_50bp=sum(territory$bins[territory$cls %in% c("quiet_inter","quiet_genic")]),
   control_fragments=sum(control$N),control_quiet=sum(control$n),mean_share=mean(control$share))
context$territory <- context$quiet_50bp/context$readable_50bp
context$pooled <- context$control_quiet/context$control_fragments
print(context)
save_scale(context,"quiet_context.tsv")
cat("Saved",nrow(results),"class and date comparisons in",tables,"\n")
