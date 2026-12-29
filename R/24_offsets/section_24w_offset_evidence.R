# 24_offsets/section_24w_offset_evidence.R
# Which scale estimates survive alternative memberships and influential tracks?
# Unit is one normalization set under a proposed run membership.
# Inputs are the 24v offsets and p99 tables, 24s copies and 24t signatures.
# Outputs are tables/p99.tsv, offsets.tsv, summary_by_set.tsv and the
# earlier spread-based classification in tables/historical/.
# Working directory is research/R
# Rscript 24_offsets/section_24w_offset_evidence.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("24_offsets/reported_annotations.R")
out <- "24_offsets/tables"
earlier <- file.path(out,"historical")
dir.create(earlier,showWarnings=FALSE)
memberships <- c("own","joint","proxy")
read_sets <- function(base) {
  data <- lapply(memberships,function(m) {
    path <- file.path(out,paste0(base,"_",m,".tsv"))
    fread(path,na.strings=c("NA",""),integer64="double",colClasses=list(character="batch"))[,membership:=m]
  })
  table <- rbindlist(data)
  setcolorder(table,c("set_id","membership"))
  table
}
p99 <- read_sets("p99")
offsets <- read_sets("offsets")
signatures <- fread(file.path(out,"signatures.tsv"))
matches <- fread(file.path(out,"proxy_identity.tsv"))
copies <- fread(file.path(out,"md5_copies.tsv"))

# 24w.1  Preserve both the original screen and the finer classification ----
# With a near-constant percentile, a 1% tolerance can group signals that
# disagree after rounding to two decimals. Keep this distinction visible.
signatures[,kind:=fcase(frac_on_0p01_grid>.99,"2dp_grid",
                         frac_integer_multiple_of_vmin>.98,"rpkm_integer",default="neither")]
p99[,signature_chr19:=signatures$kind[match(path,signatures$path)]]
p99[is.na(signature_chr19),signature_chr19:="not_checked"]
status <- p99[layer=="plotted",.(
            p99_min=min(p99_lab_rule),p99_max=max(p99_lab_rule),
            rel_spread=max(p99_lab_rule)/min(p99_lab_rule)-1,
            identical_p99=all(rule_applied),
            same_rounded=uniqueN(round(p99_lab_rule,2))==1L,
            on_grid=all(signature_chr19=="2dp_grid"),
            n=.N),by=.(set_id,membership)]
status[,label:=mapply(reported_rule,set_id,same_rounded,on_grid,n,USE.NAMES=FALSE)]
print(status[identical_p99!=same_rounded | !same_rounded])
write_precise(status,file.path(out,"rule_diagnostics.tsv"))
p99[status,on=.(set_id,membership),`:=`(identical_p99_2dp=i.same_rounded,rule_status=i.label)]
p99[layer!="plotted",`:=`(identical_p99_2dp=NA,rule_status=NA_character_)]
p99[,rule_applied:=NULL]

# Eight adult H2AK119ub inputs had already passed a normalization round.
# A plotted-minus-input difference then estimates only the final step.
print(signatures[layer=="base" & frac_on_0p01_grid>.99,.(set_id,track,kind)])
p99[set_id=="adult_ub" & layer=="base",layer:="base_chained_input"]
offsets[set_id=="adult_ub" & layer=="base",layer:="base_chained_input"]
offsets[,note:=""]
offsets[set_id=="adult_ub",note:="base = last-run input; 8/12 inputs already rnorm; percentile_term = last run only"]
offsets[n_ctrl==1 & n_mut==1,note:=ifelse(nzchar(note),paste0(note,"; single pair"),"single pair")]
write_precise(p99,file.path(out,"p99.tsv"))
write_precise(offsets,file.path(out,"offsets.tsv"))

# 24w.2  Identify which replicate means could explain the single files ----
# A mean of N tracks must have the mean of their totals. This is a necessary
# check alongside the height grid and direct file comparisons.
compare_proxy <- function(proxy,candidate,condition_label) {
  a <- p99[set_id==proxy & condition==condition_label & layer=="plotted",T_read]
  b <- p99[set_id==candidate & condition==condition_label & layer=="plotted",T_read]
  stopifnot(length(a)==1L,length(b)>0L)
  data.table(proxy=proxy,condition=condition_label,candidate=candidate,n=length(b),
             proxy_total=a,mean_total=mean(b),ratio=a/mean(b))
}
proxy_checks <- rbindlist(lapply(c("ctrl","mut"),function(g) {
  rbind(compare_proxy("proxy_mecp2","gst_adult_all16",g),
        compare_proxy("proxy_mecp2","adult_gst_250917",g),
        compare_proxy("proxy_mecp2","P13_gst",g),
        compare_proxy("proxy_k36me3","adult_k36me3",g))
}))
print(proxy_checks)
write_precise(proxy_checks,file.path(out,"proxy_totals.tsv"))
print(copies[identical==TRUE & basename(copy_path) %in% c("H2AK119ubCtrl.bw","H2AK119ubMut.bw"),
             .(track,role,copy_path)])
print(matches[order(-r),head(.SD,1L),by=proxy][,.(proxy=basename(proxy),candidate=basename(candidate),
                                               r,ratio_median,frac_within_1pct)])

# 24w.3  Compare medians and omit one library at a time ----
# The omitted track changes the mean for its own genotype only. Omit
# nothing from a genotype represented by just one sample. A control-only
# panel cannot supply any mutant/control comparison.
sensitivity <- function(x) {
  ctrl <- x[condition=="ctrl",T_read]
  mut <- x[condition=="mut",T_read]
  if (!length(ctrl) || !length(mut)) return(rep(NA_real_,3L))
  omitted <- c(if (length(ctrl)>1L) vapply(seq_along(ctrl),function(i)
                   log2(mean(mut)/mean(ctrl[-i])),numeric(1L)),
               if (length(mut)>1L) vapply(seq_along(mut),function(i)
                   log2(mean(mut[-i])/mean(ctrl)),numeric(1L)))
  c(log2(median(mut)/median(ctrl)),if (length(omitted)) range(omitted) else c(NA_real_,NA_real_))
}
batch_labels <- function(rows) {
  if (!nrow(rows)) return("")
  paste(sprintf("%s: %+.3f (%dv%d)",rows$batch,rows$log2_offset,rows$n_ctrl,rows$n_mut),collapse="; ")
}
report <- list()
for (i in seq_len(nrow(status))) {
  id <- status$set_id[i]
  member <- status$membership[i]
  x <- p99[set_id==id & membership==member & layer=="plotted"]
  est <- offsets[set_id==id & membership==member]
  lookup <- function(type,method) {
    a <- est[layer==type & scheme==method,log2_offset]
    stopifnot(length(a)<=1L)
    if (length(a)) a else NA_real_
  }
  layer_name <- if (id=="adult_ub") "base_chained_input" else "base"
  base <- lookup(layer_name,"pooled")
  pooled <- lookup("plotted","pooled")
  robust <- sensitivity(x)
  report[[i]] <- data.table(set_id=id,membership=member,n_ctrl=sum(x$condition=="ctrl"),
     n_mut=sum(x$condition=="mut"),
     p99_values=paste(sort(unique(sprintf("%.2f",x$p99_lab_rule)),method="radix"),collapse=","),
     rule_status=status$label[i],offset_pooled=pooled,offset_paired_mean=lookup("plotted","paired_mean"),
     offset_primary_pooled=lookup("plotted","primary_pooled"),
     offset_run_paired_mean=lookup("plotted","run_paired_mean"),
     per_batch=batch_labels(est[layer=="plotted" & scheme=="batch"]),
     per_run=batch_labels(est[layer=="plotted" & scheme=="run_batch"]),
     base_layer=if (layer_name %in% est$layer) layer_name else "",base_offset_pooled=base,
     plotted_minus_base_pooled=pooled-base,offset_median_based=robust[1L],
     pooled_leave_one_out_min=robust[2L],pooled_leave_one_out_max=robust[3L])
}
summary <- rbindlist(report)
print(summary[,.(set_id,offset_pooled,offset_paired_mean,offset_median_based,pooled_leave_one_out_min,
                 pooled_leave_one_out_max)])
write_precise(summary,file.path(out,"summary_by_set.tsv"))
cat("Saved final scale estimates in",out,"\n")

