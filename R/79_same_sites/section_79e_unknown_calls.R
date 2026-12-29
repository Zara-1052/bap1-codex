# 79_same_sites/section_79e_unknown_calls.R
# Could reclassifying uncertain calls erase the larger contribution of 5mCG?
# Unit: a contributing strand in a fixed site and pool, with bounded unknown counts.
# Inputs: 79d signed influences, 56a contexts and 58c strand count arrays.
# Outputs: 79_same_sites/tables/unknown.tsv
# Working directory: research/R
# Rscript 79_same_sites/section_79e_unknown_calls.R

suppressPackageStartupMessages(library(dplyr))
source("79_same_sites/linked_sites.R")
source("79_same_sites/ambiguity.R")
panel <- evoc_panel()
counts <- evoc_arrays()
weights <- readRDS(file.path(same_tables,"influence.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. Reverse the six variable flanking bases in base 4. Complementing
# each digit exchanges A with T and C with G. The middle CG is fixed.
code <- 0:4095
reverse <- integer(length(code))
for (place in 0:5) reverse <- 4*reverse+(3-(code%/%4^place)%%4)
stopifnot(all(reverse[reverse+1L]==code))
words <- cbind(panel$code,reverse[panel$code+1L])

# 2. The coefficient changes sign between the two strands. Keep the
# same sample and motif for all its ambiguous read classifications.
strand_observations <- function(w,id) {
  i <- which(w[,id]!=0)
  j <- rep(i,each=2L)
  k <- rep(1:2,length(i))
  read <- function(field) counts[, ,field,id][cbind(j,k)]
  data.frame(sample=id,panel_index=j-1L,strand=k,word=words[cbind(j,k)],
      coefficient=w[j,id]*ifelse(k==1,1,-1),
      M=read(1),H=read(2),T=read(3),C=read(4),total=read(5),row.names=NULL)
}
example <- strand_observations(weights[["each1 A"]],colnames(weights[[1]])[1])
print(head(filter(example,T>M+H | total>T+C)))
print(classification_range(example,"M_minus_halfT",FALSE))

# 3. A negative M minus T/2 in these negative adult contrasts means
# that M accounts for more than half of T. If zero enters the bounds,
# reclassification alone could erase this comparison under that rule.
bound_setting <- function(name) {
  w <- weights[[name]]
  parts <- strsplit(name," ",fixed=TRUE)[[1]]
  x <- bind_rows(lapply(colnames(w),function(id) strand_observations(w,id)))
  results <- list()
  for (field in names(call_scores)) for (include in c(FALSE,TRUE)) {
    range <- classification_range(x,field,include)
    if (!include) stopifnot(range$lo-1e-9<=range$measured,range$hi+1e-9>=range$measured)
    results[[length(results)+1L]] <- data.frame(rule=parts[1],label=parts[2],field,extra_included=include,range)
  }
  cat(name,nrow(x),"strand contributions\n")
  bind_rows(results)
}
parts <- parallel::mclapply(names(weights),bound_setting,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
limits <- bind_rows(parts)
print(limits %>% filter(field=="M_minus_halfT") %>%
        select(rule,label,extra_included,measured,lo,hi,motif_lo,motif_hi))
write_precise(limits,file.path(same_tables,"unknown.tsv"))
cat(nrow(limits),"conditional bounds in",same_tables,"\n")
