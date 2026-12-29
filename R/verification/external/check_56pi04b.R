# Rscript verification/external/check_56pi04b.R
source("56_pilot/pilot_contrasts.R")
source("verification/external/direction_checks.R")
# Separate the sign of a numerical zero from interval decisions.
# Coverage is constant for complete pairs (both = 1) and one-call
# selections (depth = 1). With exactly one strand both = 0.
checks <- changes <- list()
for (name in c("pilot_effects","pilot_genotypes")) {
  key <- c("mode","group","comparison","metric","response","result")
  current <- read_tsv(file.path(pilot_folder,paste0(name,".tsv.gz")))
  previous <- read_parquet(file.path(direction_checks,"pilot_report",paste0(name,".parquet")))
  id <- function(x) do.call(paste,x[key])
  old <- previous[match(id(current),id(previous)),]
  d <- function(x) (x$lo>0)-(x$hi<0)
  reported <- d(old)
  now <- d(current)
  i <- which(reported!=now)
  constant <- (current$response=="both" & current$mode!="single_adjusted") |
              (current$response=="depth" & current$mode=="one_each")
  if (length(i)) {
    changes[[name]] <- data.frame(name,current[i,key],prior_lo=old$lo[i],prior_hi=old$hi[i],
                              lo=current$lo[i],hi=current$hi[i],constant=constant[i])
    stopifnot(all(constant[i]),max(abs(old$lo[i]),abs(old$hi[i]),abs(current$lo[i]),abs(current$hi[i]))<1e-8)
  }
  checks[[name]] <- data.frame(name,n=nrow(current),printed_decisions=length(i),
          nonconstant_decisions=sum(!constant[i]),largest_estimate_error=max(abs(old$value-current$value)),
          largest_limit_error=max(abs(old$lo-current$lo),abs(old$hi-current$hi)))
}
if (length(changes)) write_precise(do.call(rbind,changes),"verification/external/56pi04_decisions.tsv.gz")
report <- do.call(rbind,checks)
print(report)
write_precise(report,"verification/external/56pi04_intervals.tsv")

# Re-identify changed memberships using the explicit list of windows
# from chromosome-level annotation, outside the pilot assignment code.
windows <- read_tsv("53_sequence/tables/gene_end_windows.tsv.gz")
support <- read_tsv(file.path(pilot_folder,"end_support.tsv"))
added <- lost <- integer(nrow(support))
for (chr in intersect(unique(windows$chrom),autosomes)) {
  data <- pilot_chromosome(chr)
  reference <- normal_reference(data)
  conditions <- lapply(1:4,function(j) pilot_response(data,j,reference)$eligible)
  for (k in which(support$chrom==chr)) {
    z <- support[k,]
    active <- windows[windows$chrom==chr & windows$group==z$group,]
    use <- conditions[[match(z$sample,pilot_ids)]][[z$mode]]
    added[k] <- sum(use & data$sites$start %in% active$start[active$restored])
    lost[k] <- sum(use & data$sites$start %in% active$start[active$original])
  }
}
stopifnot(all(support$added==added),all(support$removed==lost),all(support$original+added-lost==support$restored))
cat(sum(added),"added and",sum(lost),"removed across repeated P20 panels\n")
out <- list()
for (name in c("mice","effects","genotypes")) {
  data <- read_tsv(file.path(pilot_folder,"restored",paste0("end_",name,".tsv.gz")))
  stopifnot(!any(data$availability_changed))
  flips <- data$sign_change & pmax(abs(data$value_before),abs(data$value_after))>1e-8
  crossing <- if (name=="mice") rep(FALSE,nrow(data)) else data$interval_change
  out[[name]] <- data.frame(name,rows=nrow(data),signs=sum(data$sign_change),
               signs_beyond_roundoff=sum(flips),intervals=sum(crossing),maximum=max(abs(data$difference)))
  if (any(crossing)) print(data[crossing,c("mode","group","comparison","metric","response","result","hi_before","hi_after")])
}
write_precise(do.call(rbind,out),"verification/external/56pi04_ends.tsv")
