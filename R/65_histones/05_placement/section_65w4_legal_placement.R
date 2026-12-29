# 65_histones/05_placement/section_65w4_legal_placement.R
# Would a different peak set overlap this often if each query had
# moved uniformly within the specified footprint?
# Unit    Every overlapping query-target pair at one observed peak width.
# Inputs  65w unmasked, staged coordinates for H2AK119ub and H2A.Z.
# Outputs 65_histones/05_placement/tables/<study>_<mode>_{pairs.tsv,
#         supported.tsv.gz,widths.rds}, reporting 836 comparisons in total.
# From research/R in mariner_env run
# Rscript 65_histones/05_placement/section_65w4_legal_placement.R

source("65_histones/05_placement/allowed_starts.R")
source("shared/precision.R")
# For the separately staged 65w7 sensitivity use HISTONE_COORDINATES=adult_full
# or HISTONE_COORDINATES=ub_reports. The default retains the 65w archive.
variant <- Sys.getenv("HISTONE_COORDINATES","archive")
stopifnot(variant %in% c("archive","adult_full","ub_reports"))
folder <- "65_histones/05_placement/tables"
if (variant!="archive") folder <- file.path(dirname(folder),"coordinates",variant)
families <- data.frame(study=c("S1G_candidate","H2AZ","H2AZ"),
                       geometry=c("fullpeak","fullpeak","summit"))
chosen <- Sys.getenv("HISTONE_FAMILY","")
if (nzchar(chosen)) families <- families[paste(families$study,families$geometry,sep="_")==chosen,]
stopifnot(nrow(families)>0L)

# 1. A moved query must fit entirely within one merged segment.
# Inspect unsupported observations before imposing that same rule on
# the measured numerator. Preserve hits per peak and overlapping pairs.
measure_support <- function(query,space) {
  inside <- overlapsAny(as_ranges(query),as_ranges(space),type="within")
  data.frame(query[, ..bed_key],index=seq_len(nrow(query)),inside,
             width=query$end-query$start)
}
development <- readRDS(file.path(folder,"S1G_candidate.rds"))$masked
loss <- measure_support(development$fullpeak$Dev_dn,development$universe$Dev)
print(table(loss$inside))
print(head(loss))

# 2. An allowed segment of length L contributes L-w+1 positions at
# width w if w<=L. Count each target hit separately. Divide by the
# number of positions and give each observed query one vote.
pair_expectation <- function(name,ref,q,space,target) {
  support <- measure_support(q,space)
  width <- support$width
  inside <- support$inside
  counts <- countOverlaps(as_ranges(q),as_ranges(target))
  prefix <- prefix_pair_probability(space,target,width)
  sizes <- sort(unique(width[inside]))
  occurrences <- tabulate(match(width[inside],sizes),nbins=length(sizes))
  starts <- count_starts(space$end-space$start,sizes)
  pairs <- pair_starts(space,target,sizes)
  stopifnot(length(sizes)>0L,all(starts>0),all(pairs>=0))
  expected <- sum(occurrences*pairs/starts)
  old <- sum(prefix[inside])
  observed <- sum(counts[inside])
  stopifnot(expected>0 || observed==0)
  summary <- data.frame(query=name,target=ref,
      different_group=sub("_(up|dn)$","",name)!=sub("_(up|dn)$","",ref),
      archived_n=nrow(q),archived_hits=sum(counts),duplicate_prefix_mean=sum(prefix),
      n=sum(inside),hit_peaks=sum(counts[inside]>0),pairs=observed,
      prefix_expected=old,legal_expected=expected,
      reverses=(observed-old)*(observed-expected)<0,
      informative=observed>=10 & expected>=10 & old>=10)
  list(summary=summary,widths=data.frame(width=sizes,occurrences,starts,pairs,
       probability=pairs/starts),counts=counts)
}
example <- pair_expectation("Dev_dn","GenoLate_dn",development$fullpeak$Dev_dn,
                            development$universe$Dev,development$fullpeak$GenoLate_dn)
print(example$summary)
print(head(example$widths))

# 3. The reciprocal orientation changes the footprint even when the
# raw number of pairs agrees. The descriptive count floor of ten
# was chosen after the sparsity became apparent.
for (i in seq_len(nrow(families))) {
  study <- families$study[i]
  mode <- families$geometry[i]
  input <- readRDS(file.path(folder,paste0(study,".rds")))$masked
  sets <- input[[mode]]
  summaries <- support <- widths <- list()
  for (name in names(sets)) {
    space <- input$universe[[sub("_(up|dn)$","",name)]]
    q <- sets[[name]]
    linked <- measure_support(q,space)
    linked$query <- name
    for (ref in names(sets)) {
      result <- pair_expectation(name,ref,q,space,sets[[ref]])
      key <- paste(name,ref,sep=".")
      summaries[[key]] <- data.frame(study,geometry=mode,result$summary)
      widths[[key]] <- result$widths
      linked[[ref]] <- result$counts
    }
    support[[name]] <- linked
    cat(format(Sys.time()),study,mode,name,sum(linked$inside),"of",nrow(q),"supported\n")
  }
  prefix <- file.path(folder,paste(study,mode,sep="_"))
  results <- do.call(rbind,summaries)
  print(with(subset(results,different_group),table(informative,reverses)))
  write_precise(results,paste0(prefix,"_pairs.tsv"))
  write_precise(do.call(rbind,support),paste0(prefix,"_supported.tsv.gz"))
  saveRDS(widths,paste0(prefix,"_widths.rds"))
  cat("Saved",nrow(results),"ordered comparisons in",prefix,"tables\n")
}
