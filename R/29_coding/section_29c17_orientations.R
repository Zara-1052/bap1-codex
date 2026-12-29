# 29_coding/section_29c17_orientations.R
# Does the position with the larger H3K36me2 change also show the larger H3K27me1 or H3K27me3 response?
# Unit    One gene-specific high-low pair, then average weight per block across independent nominations.
# Inputs  29c15 profiles, 29c16 me1-only comparison and the registered 29k02 pairs.
# Outputs 29_coding/tables/ within_orientation_initial pairs, support and pooled block weights.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c17_orientations.R

library(data.table)
setDTthreads(1L)
source("29_coding/nominate_blocks.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
rules <- list(map30=c("internal","all"),unique="internal")
previous <- readRDS(file.path(within_out,paste0("me1_assignments_",study_stage,".rds")))

# 29c17.1  Examine one disjoint assignment and both selected positions ----
# One male and one female pair nominate the gene's largest and
# smallest H3K36me2 change. Independent controls supply the baseline.
# Two remaining pairs evaluate whether the ordering recurs.
sample <- load_blocks("map30")
choice <- nominate_blocks(sample,"internal","k36",1L)
print(choice$header)
rows <- c(choice$pair$h[1L],choice$pair$l[1L])
print(cbind(sample$blocks[rows,.(id,block,ordinal,midpoint,me1_effect,adult_effect)],
            selected=choice$assigned[rows],control=choice$control[rows],checked=choice$validation[rows]))
trial <- fit_nomination(sample,"map30","internal","k36",1L,study_stage)
print(trial$records[,.(match,baseline,n,ess,assigned,validation,adult_effect,me1_effect)])

# 29c17.2  Hold one member of each sex in every role ----
# Enumerate all 36 assignments. The inverse comparison uses the
# two me1 halves. Blocks at the two extremes always share a gene.
# A failed fit leaves an explicit exclusion and cannot contribute
# to the final average if a split is missing.
results <- rejections <- selected_pairs <- readouts <- pooled <- list()
for (policy in names(rules)) {
  data <- load_blocks(policy)
  d <- data$blocks
  for (area in rules[[policy]]) for (driver in c("me1","k36")) {
    n <- if (driver=="me1") 2L else length(k36_roles())
    alternatives <- parallel::mclapply(seq_len(n),function(i)
       fit_nomination(data,policy,area,driver,i,study_stage),mc.cores=min(workers,n))
    bad <- which(!vapply(alternatives,is.list,TRUE))
    if (length(bad)) stop("Fit failed in split ",bad[1L]," ",alternatives[[bad[1L]]])
    label <- paste(policy,area,driver)
    results[[label]] <- rbindlist(lapply(alternatives,"[[","records"))
    rejections[[label]] <- rbindlist(lapply(alternatives,"[[","failed"))
    selected_pairs[[label]] <- rbindlist(lapply(alternatives,"[[","pairs"))
    cat(label,nrow(results[[label]]),"successful and",nrow(rejections[[label]]),"unsupported fits\n")

    # 29c17.3  Average by position before inspecting outcomes ----
    # Each gene receives equal total weight in the two arms.
    # The 29c16 me1 nomination with chromatin adjustment is an
    # independent implementation of the same both-mark comparison.
    labels <- unique(unlist(lapply(alternatives,function(x)names(x$weights))))
    for (spec in labels) {
      series <- lapply(alternatives,function(x)x$weights[[spec]])
      if (any(vapply(series,is.null,TRUE))) {
        cat("Incomplete set",label,spec,"\n")
        next
      }
      w <- matrix(0,nrow(d),2L)
      for (entry in series) w <- w+block_masses(d,entry,entry$weight)
      w <- w/n
      stopifnot(max(abs(colSums(w)-1))<1e-8)
      parts <- strsplit(spec," ",fixed=TRUE)[[1]]
      tag <- data.table(mode=policy,area=area,driver=driver,match=parts[1L],baseline=parts[2L],
                        nomination=if (driver=="me1") "mean" else "k36_ensemble")
      if (policy=="map30" && driver=="me1" && parts[1L]=="both") {
        ix <- which(vapply(previous,function(x) {
          h <- x$tag
          h$mode==policy && h$area==area && h$match=="chromatin" &&
             h$baseline==parts[2L] && h$nomination=="mean"
        },TRUE))
        stopifnot(length(ix)==1L)
        prior <- previous[[ix]]$weights
        j <- match(prior$block,d$block)
        stopifnot(all(!is.na(j)),max(abs(w[j,1L]-prior$high))<1e-8,
                  max(abs(w[j,2L]-prior$low))<1e-8)
      }
      frame <- arm_table(d,w)
      readouts[[length(readouts)+1L]] <- list(tag=tag,weights=frame)
      if (policy=="map30") pooled[[length(pooled)+1L]] <- cbind(frame,tag)
    }
  }
}
support <- rbindlist(results)
summary <- support[,.(supported=.N,min_ess=min(ess),n_genes=min(n),maximum_smd=max(smd),
    assignment=mean(assigned),held=mean(validation),held_min=min(validation),held_max=max(validation),
    held_rate=mean(held_rate),gap=mean(mean_separation),adult_lower_rate=mean(adult_lower_rate)),
    by=.(mode,area,driver,match,baseline)]
failures <- rbindlist(rejections,fill=TRUE)
if (!nrow(failures)) failures <- data.table(mode=character(),area=character(),driver=character(),
                     match=character(),baseline=character(),split=character(),reason=character())
print(summary[mode=="map30" & area=="internal",.(driver,match,baseline,supported,min_ess,held,held_rate)])
write_precise(support,stage_name("within_orientation","support",TRUE))
write_precise(summary,stage_name("within_orientation","summary"))
write_precise(failures,stage_name("within_orientation","failures"))
write_precise(rbindlist(selected_pairs),stage_name("within_orientation","pairs",TRUE))
write_precise(rbindlist(pooled),stage_name("within_orientation","weights",TRUE))
saveRDS(readouts,file.path(within_out,paste0("orientation_assignments_",study_stage,".rds")))
cat("Saved",nrow(support),"fits and",length(readouts),"ensembles in",within_out,"\n")
