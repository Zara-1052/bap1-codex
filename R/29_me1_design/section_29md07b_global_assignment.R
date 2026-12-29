# 29_me1_design/section_29md07b_global_assignment.R
# Does the earlier global matching rule support the same conclusion?
# Unit    a same-color candidate edge linking a report row and a PDF symbol at one tolerance
# Inputs  29md07 projected and observed symbols with independent color classes
# Outputs 29_me1_design/tables/ historical figure geometry, provisional mapped rows and order differences
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md07b_global_assignment.R

library(data.table)
setDTthreads(1L)
source("29_me1_design/point_assignment.R")
out <- page_root
tolerances <- c(.001,.002,.005,.01,.02,.05)

# 29md07b.1  Revisit the interrupted global computation ----
# The 0.0015-point component proof in 29md07 finished first
# in the original analysis. Recompute the older six thresholds
# separately to expose its sensitivity to ambiguous assignments.
for (tag in c("C","B")) {
  x <- readRDS(file.path(out,paste0("symbols_",tag,".rds")))
  n <- nrow(x$data)
  match <- NULL
  records <- list()
  for (tol in tolerances) {
    result <- global_assignment(x$predicted,x$observed,x$significant,x$color,tol,match)
    ids <- result$assigned
    good <- ids>0L
    stopifnot(!anyDuplicated(ids[good]),all(x$significant[good]==x$color[ids[good]]))
    if (all(good) && is.null(match)) match <- ids
    rec <- cbind(x$axes,tolerance=tol,support_edges=result$n_links,matched=sum(good),all_reconstructed=all(good))
    print(rec)
    records[[length(records)+1L]] <- rec
  }

  # 29md07b.2  Keep the first complete answer and measure reassignment ----
  # Positions that can exchange symbols are not unique
  # biological identities. Both assignments retain the FDR color.
  prefix <- file.path(out,paste0("figure_",tag,"_"))
  write_precise(rbindlist(records),paste0(prefix,"geometry.tsv"))
  if (!is.null(match)) {
    mapped <- x$points[match]
    details <- data.table(j=mapped$j,x=x$predicted[,1L],observed_x=mapped$x,y=x$predicted[,2L],observed_y=mapped$y,
        residual=point_distance(x$predicted,x$observed[match,]),color=mapped$fill,significant=x$significant)
    ordered <- fread(paste0(prefix,"ordered_points.tsv.gz"),dec=".")
    changed <- which(ordered$j!=mapped$j)
    write_precise(cbind(x$data,details),paste0(prefix,"mapped.tsv.gz"))
    write_precise(data.table(row=changed,ordered=ordered$j[changed],earlier=mapped$j[changed]),
                  paste0(prefix,"reassigned.tsv.gz"))
    cat(tag,length(changed),"different symbolic assignments\n")
  }
}
cat("Saved earlier matching sensitivity in",out,"\n")

