source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_visibility/tables"
source("27_esc/window_features.R")
source("shared/measurements.R")
# The probe command was not retained. Check which starts reproduce
# the five reported extra-N counts on a 10 kb grid.
short <- record("29_visibility/historical","short_reference_probe.tsv")
probe <- fread(file.path(reference,"../logs/reference_mask_probe.txt"),skip=1L,header=FALSE,
               col.names=c("chrom","bp","lab_N","core_N","other_mismatch","extra_N"))
sizes <- fread("04_reference/tables/sequence.tsv")
hits <- rbindlist(lapply(seq_len(nrow(probe)),function(i) {
   chr <- probe$chrom[i]
   mask <- readRDS(file.path("27_esc/tables/regions/hidden",paste0(chr,".rds")))
   s <- seq(0,sizes[chrom==chr,length]-probe$bp[i],by=10000L)
   n <- hidden_bases(mask,s,s+probe$bp[i])
   data.table(chrom=chr,start=s[n==probe$extra_N[i]],tested=length(s))
}))
write_precise(hits,"verification/chromatin/29v02_probe_starts.tsv")
stopifnot(nrow(hits)==5L,uniqueN(hits$start)==1L,all(hits$start==short$start))
compare_tables("29v02_probe",short[,names(probe),with=FALSE],probe,"chrom")
total <- new("recovery_totals.tsv")
stopifnot(identical(total$scope,c("probe","pilot","adult")),
     all(total$total==c(5000,1967003,15739788)),all(total$gained==c(2007,795785,6144115)),
     all(total$gained_mate==c(2006,795766,6143988)),all(total$same==c(2492,954953,7671347)),
     all(total$shared==c(2492,955067,7672136)),total[scope=="adult",lost]==5041L)
fixed <- new("fixed_positions.tsv")
stopifnot(nrow(fixed)==27L,all(fixed[,uniqueN(method),by=.(model,area)]$V1==3L))
cat("All three reported recovery totals, nine fixed comparison rows verified.\n")
# The archived median of the H3K27me3 track was printed in
# single precision. Compare that value as a binary32 observation.
x <- new("visibility_tiers.tsv")
y <- old("visibility_tiers.tsv")
y[,median_delta:=float32(median_delta)]
compare_tables("29v22_tiers",x,y,"high",c("typical_run","eligible180"),atol=1e-14)
file <- "visibility_restrictions.tsv"
continuous <- c("case_rate","other_rate","diff","diff_lo","diff_hi","rr","rr_lo","rr_hi","fraction_events_captured")
compare_tables("29v22_restrictions",new(file),old(file),c("exposure","subset","endpoint"),
    continuous,atol=1e-10,thresholds=list(rr=1,diff=0,diff_lo=0,diff_hi=0))
# Refit propagation through log ratio limits. Use 1e-9 + 1e-9
# relative for the independent GLMs, with exact support and signs.
for (type in c("omissions","weights","ring_signal","events")) {
  file <- paste0("visibility_",type,if (type %in% c("weights","omissions")) ".tsv.gz" else ".tsv")
  x <- new(file)
  y <- old(file)
  key <- intersect(names(y),c("exposure","model","visibility","omitted","endpoint","landmark"))
  vals <- setdiff(names(y),c(key,"n_case","n_rest","n_terms","events_case","events_rest"))
  thresholds <- setNames(lapply(vals,function(k)if (startsWith(k,"relative")) 1 else 0),vals)
  compare_tables(paste0("29v23_",type),x,y,key,vals,atol=1e-9,rtol=1e-9,thresholds=thresholds)
}
stopifnot(!nrow(new("visibility_unsupported.tsv")),!nrow(old("visibility_unsupported.tsv")))
ring <- record("29_raw/tables","ring_matched.tsv")
new <- new("visibility_events.tsv")[exposure=="acquired" & visibility==FALSE]
new[,earlier:=c(raw="raw",context="context",ring_base="baseline_me3",ring_k36="plus_K36")[model]]
old <- ring[new,on=c(model="earlier",feature="endpoint")]
for (name in c("relative","relative_low","relative_high"))
    stopifnot(max(abs(old[[name]]-new[[name]]),na.rm=TRUE)<1e-8)
stopifnot(all(abs(old$new-new$rate_case)<1e-10),all(abs(old$rest-new$rate_rest)<1e-10))
cat(nrow(new),"prior RING1B contrasts checked. No failed match.\n")
