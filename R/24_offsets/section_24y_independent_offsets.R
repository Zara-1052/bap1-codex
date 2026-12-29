# 24_offsets/section_24y_independent_offsets.R
# How much do registration, estimation and summation change these offsets?
# Unit is a library under each 24x coverage rule, then a paired batch.
# Inputs are the independent 24x totals and both 24a precision branches.
# Outputs in tables/independent include offsets_verify.tsv, per_library.tsv,
# float32_reproduction.tsv, estimates.tsv and the re-numbered date effects.
# Working directory is research/R
# Rscript 24_offsets/section_24y_independent_offsets.R

library(data.table)
setDTthreads(1L)
source("24_offsets/set_offsets.R")
out <- "24_offsets/tables/independent"
main <- "24_scale/tables"
previous <- fread(file.path(main,"historical/p99_other_marks.tsv"),integer64="double")
current <- fread(file.path(main,"p99_other_marks.tsv"),integer64="double")
files <- list.files(out,pattern="^totals_.*[.]tsv$",full.names=TRUE)
stopifnot(length(files)==7L)
columns <- c("T_nonN","T_opusbins64","T_all","T_opus_f32")

# 24y.1  Give the two genotype groups equal weight, then pair by collection ----
# Use the number on the plot, then the registered library identity, for
# H3K27me3. For H2A.Zub use its sequencing run as a second grouping.
contrasts <- individual <- precision <- estimators <- list()
for (file in files) {
  id <- sub("[.]tsv$","",sub("^totals_","",basename(file)))
  d <- fread(file,integer64="double",colClasses=list(character=c("batch","batch_alt")),
             na.strings=c("NA",""))
  groups <- "batch"
  if (any(!is.na(d$batch_alt) & nzchar(d$batch_alt))) groups <- c(groups,"batch_alt")
  for (column in intersect(columns,names(d))) {
    y <- d[[column]]
    observation <- paste(id,column)
    row <- function(data,scheme,batch) {
      data.table(set=id,total=column,scheme=scheme,batch=batch,n_ctrl=sum(data$genotype=="ctrl"),
                 n_mut=sum(data$genotype=="mut"),log2_offset=depth_offset(data[[column]],data$genotype))
    }
    entries <- list(row(d,"pooled","all"))
    for (group in groups) {
      estimates <- rbindlist(lapply(sort(unique(d[[group]]),method="radix"),function(batch_id)
                  row(d[d[[group]]==batch_id],group,batch_id)))
      usable <- estimates[is.finite(log2_offset),log2_offset]
      pair <- data.table(set=id,total=column,scheme=paste0(group,"_paired_mean"),batch="mean",
                         n_ctrl=length(usable),n_mut=length(usable),log2_offset=mean(usable))
      entries <- c(entries,list(estimates,pair))
    }
    if (id=="adult_gst16") entries <- c(entries,list(row(d[batch!="260404"],
                                              "pooled_without_260404","250724+250917")))
    contrasts[[observation]] <- rbindlist(entries)
    control_mean <- mean(y[d$genotype=="ctrl"])
    individual[[observation]] <- d[,.(set=id,track,genotype,batch,total=column,value=y,
                                     log2_vs_ctrl_mean=log2(y/control_mean))]
  }

  # 24y.2  Compare the original single-precision and repaired estimates ----
  if ("T_opus_f32" %in% names(d)) {
    comparison <- d[,.(track,stored_opus=previous$readable_total[match(track,previous$track)],
                      reimpl_f32=T_opus_f32,float64_opusbins=T_opusbins64,
                      rerun_opus=current$readable_total[match(track,current$track)])]
    stopifnot(!anyNA(comparison))
    comparison[,`:=`(exact_match=stored_opus==reimpl_f32,f32_over_f64=reimpl_f32/float64_opusbins,
                     rerun_over_f64=rerun_opus/float64_opusbins)]
    precision[[id]] <- comparison

    # A ratio of group means need not equal a geometric mean of
    # replicate pairs. Both estimators use the corrected date labels.
    d[,number:=as.integer(sub(".*([0-9])[.]bw$","\\1",track))]
    d[,date:=if (id=="adult_me3") batch_alt else batch]
    estimators[[id]] <- d[order(number),{
      ctrl <- T_opusbins64[genotype=="ctrl"]
      mut <- T_opusbins64[genotype=="mut"]
      stopifnot(length(ctrl)==length(mut))
      list(set=id,n=length(mut),log2_of_means=log2(mean(mut)/mean(ctrl)),
           mean_of_paired_log2=mean(log2(mut/ctrl)))
    },by=date]
  }
}
write_precise(rbindlist(contrasts),file.path(out,"offsets_verify.tsv"))
write_precise(rbindlist(individual),file.path(out,"per_library.tsv"))
write_precise(rbindlist(precision),file.path(out,"float32_reproduction.tsv"))
write_precise(rbindlist(estimators),file.path(out,"estimates.tsv"))
print(rbindlist(estimators))
print(rbindlist(contrasts)[set=="adult_me3" & total=="T_opusbins64"])
cat("Saved independent estimates in",out,"\n")

