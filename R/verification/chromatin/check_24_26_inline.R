# Rscript verification/chromatin/check_24_26_inline.R
# Check the original one-command offset table and both recorded
# versions of the IgG2 deletion marker probabilities.
source("verification/chromatin/compare_tables.R")
source("shared/precision.R")
root <- "../reviews/opus_audit"
out <- "verification/chromatin"
lines <- readLines(file.path(root,"norm_compare/logs/csif_binsize_offsets.log"),warn=FALSE)
values <- fread("24_normalization/tables/csif_binsize_offsets.tsv",na.strings="NA")
# The console shows one row per comparison with repeated labels
# suppressed. A new mark resets the suffix before carrying it down.
rows <- lines[4:(length(lines)-1)]
system_id <- trimws(substr(rows,1,6))
mark <- trimws(substr(rows,8,16))
suffix <- trimws(substr(rows,18,28))
for (i in 2:length(rows)) {
  if(!nzchar(system_id[i])) system_id[i] <- system_id[i-1L]
  if(!nzchar(mark[i])) {
    mark[i] <- mark[i-1L]
    if(!nzchar(suffix[i])) suffix[i] <- suffix[i-1L]
  }
}
tail <- fread(text=paste(substring(rows,30L),collapse="\n"),header=FALSE,
      col.names=c("unit","1000","5000","10000"))
prior <- cbind(data.table(system=system_id,mark,suffix),tail)
long <- melt(prior,id.vars=c("system","mark","suffix","unit"),
    variable.name="bin",value.name="printed",variable.factor=FALSE)
long[,bin:=as.integer(bin)]
key <- c("system","mark","suffix","unit","bin")
a <- values[,.(system,mark,suffix,unit,bin,printed=round(S,3))]
compare_tables("24nr_logged",a,long,key)
print(prior)
write_precise(merge(long,values,by=key),file.path(out,"24nr_printed_offsets.tsv"))

# Nine one-sided probabilities were first appended to an earlier log.
# Under each null, test the chance of at least kc core events given
# the sum of core and flank events and the two usable lengths.
igg <- fread("26_igg/tables/deletion/event_tests.tsv")
y <- igg[boundary=="verifier" & setting=="IgG2_no_stack"]
y[,prob:=null_ratio*core_bp/(null_ratio*core_bp+flank_bp)]
y[,p_again:=pbinom(kc-1L,kc+kf,prob,lower.tail=FALSE)]
stopifnot(all(y$p_again==y$p))
y[,printed:=sprintf("IgG2 %s stack removed R0 %s P=%.2e",
        ifelse(rule=="int300","value/300",rule),ifelse(null_ratio==1,"1.0",as.character(null_ratio)),p_again)]
for(file in c("followup_checks.log","followup_pvalues.log")) {
    text <- readLines(file.path(root,"igg_new/verify/logs",file),warn=FALSE)
    printed <- grep("^IgG2 .* stack removed R0",text,value=TRUE)
    stopifnot(length(printed)==9L,setequal(y$printed,printed))
}
print(y[,.(rule,kc,kf,null_ratio,p_again)])
write_precise(y,file.path(out,"26w_inline.tsv"))
cat("All 42 offsets and both sets of nine probabilities matched\n")

