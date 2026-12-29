# 53_sequence/section_53s_decomposition.R
# At comparable normal levels, how much of the sequence association remains?
# Unit: a fitted change per reference SD within 500 bp windows, in percentage points.
# Inputs: 53r regional summaries from both assays and control definitions.
# Outputs: 53_sequence/tables/decomposed_*.tsv.gz and decomposition_{profiles,
# contrasts,ineligible}_* plus separate endpoint variants.
# Working directory: research/R
# Rscript 53_sequence/section_53s_decomposition.R

suppressPackageStartupMessages(library(dplyr))
source("53_sequence/composition_fits.R")
root <- "53_sequence/decomposition"
tables <- "53_sequence/tables"
data.table::setDTthreads(1L)
datasets <- c("lab","He")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. Inspect the seven-variable cross-products and the two weighting
# schemes for a single chromosome. Ratios H/T are left unconstrained
# when H and T were measured in different assays.
first <- readRDS(file.path(root,"lab/chr1.rds"))
i <- with(first$meta,which(series=="lab" & group=="loss" & sample=="adult_ctrl" & split=="11"))
print(first$meta[i, ])
print(composition_fit(first$values[i, ],"common")[,components])

# 2. Group the chromosome sums with identical sample order under
# both definitions of total. Reject estimates with sparse support.
for (dataset in datasets) {
  pieces <- lapply(autosomes,function(chr) readRDS(file.path(root,dataset,paste0(chr,".rds"))))
  records <- list(meta=bind_rows(lapply(pieces,"[[","meta")),values=do.call(rbind,lapply(pieces,"[[","values")))
  samples <- if (dataset=="lab") stage_names else c("He7","He79")
  groups <- split(seq_len(nrow(records$meta)),paste(records$meta$series,records$meta$group))
  compare_group <- function(rows) {
    info <- records$meta[rows[1],c("series","group")]
    data <- sum_composition(records,rows,samples)
    counts <- data$support[,1, ]
    header <- data.frame(info,tiles_min=min(counts[1, ]),tiles_max=max(counts[1, ]),
       dyads_min=min(counts[2, ]),dyads_max=max(counts[2, ]),row.names=NULL)
    if (header$tiles_min<200 || min(data$support[1, , ])<40L)
      return(list(failed=data.frame(header,why="under 200 total windows or <40 after a chromosome omission")))
    raw <- fits <- estimates <- list()
    for (s in 1:4) for (j in seq_along(samples)) {
      x <- data$sums[seq_along(profile_details),j,1,s]
      names(x) <- profile_details
      percentages <- c("T","H","T1","H1","T2","H2")
      x[percentages] <- x[percentages]/counts[1,s]
      raw[[length(raw)+1L]] <- data.frame(info,sample=samples[j],split=age_screens[s],
                   windows=counts[1,s],dyads=counts[2,s],as.list(x),row.names=NULL)
    }
    for (model in models_composition) {
      fit <- fit_composition_array(data$sums,model)
      fits[[model]] <- fit
      estimates[[model]] <- composition_estimates(header,model,fit)
    }
    cat(dataset,header$series,header$group,header$tiles_min,"or more windows\n")
    list(header=header,raw=bind_rows(raw),estimates=bind_rows(estimates),fits=fits)
  }
  parts <- parallel::mclapply(groups,compare_group,mc.cores=workers)
  bad <- which(!vapply(parts,is.list,TRUE))
  if (length(bad)) stop(names(groups)[bad[1]]," ",parts[[bad[1]]])
  # 3. Directly compare both fits on the same deletion before forming
  # limits. An absent reference does not generate a contrast.
  comparisons <- list()
  for (series in unique(records$meta$series)) for (j in seq_len(nrow(group_pairs))) {
    a <- parts[[paste(series,group_pairs$group[j])]]
    b <- parts[[paste(series,group_pairs$other[j])]]
    if (is.null(a$fits) || is.null(b$fits)) next
    header <- data.frame(a$header,other=group_pairs$other[j])
    for (model in models_composition) comparisons[[length(comparisons)+1L]] <-
           composition_estimates(header,model,a$fits[[model]]-b$fits[[model]])
  }
  results <- bind_rows(lapply(parts,"[[","estimates"))
  failed <- bind_rows(lapply(parts,"[[","failed"))
  if (!nrow(failed)) failed <- data.frame(series=character(),group=character(),tiles_min=integer(),
                     tiles_max=integer(),dyads_min=integer(),dyads_max=integer(),why=character())
  profiles <- bind_rows(lapply(parts,"[[","raw"))
  print(results %>% filter(group %in% c("loss","gain","stable"),feature=="TM",series==dataset,
             effect %in% c("adult_ctrl","He7"),component %in% c("H","amount","remainder")) %>%
          select(group,effect,component,value,lo,hi))
  write_precise(failed,file.path(tables,paste0("decomposition_ineligible_",dataset,".tsv")))
  data <- list(decomposed=results,decomposition_profiles=profiles,decomposition_contrasts=bind_rows(comparisons))
  for (tag in names(data)) {
    d <- data[[tag]]
    extra <- endsWith(d$group,"_restored")
    prefix <- file.path(tables,paste0(tag,"_",dataset))
    write_precise(d[!extra, ],paste0(prefix,".tsv.gz"))
    write_precise(d[extra, ],paste0(prefix,"_full_end.tsv.gz"))
  }
  cat("Saved",dataset,"estimates and control profiles in",tables,"\n")
}
