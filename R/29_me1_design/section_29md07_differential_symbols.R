# 29_me1_design/section_29md07_differential_symbols.R
# Can one match every plotted symbol to an interval at the stated subpixel tolerance?
# Unit    a v2 DiffBind row and a colored PDF drawing in the volcano or concentration panel
# Inputs  29md05 path and text boxes and the original 29c01 v2 report
# Outputs 29_me1_design/tables/ ordered matches, affine axes, component sizes and concentration tick test
# From research/R in mariner_env run
# Rscript 29_me1_design/section_29md07_differential_symbols.R

library(data.table)
setDTthreads(1L)
source("29_me1_design/point_assignment.R")
out <- page_root
source_file <- report_sources()[["v2"]]
report <- as.data.table(tsv_decimal(source_file))
objects <- figure_objects()
dots <- objects[fill %in% c(magenta,purple)]
panels <- list(B=dots[x0>260 & y0<195],C=dots[x0<240 & y0>200 & y0<411 & fill==magenta])
tolerances <- c(.0015,.003,.006,.012,.025)
stopifnot(nrow(panels$B)==nrow(report),nrow(dots[x0<240 & y0>200 & y0<411])==902L)

# 29md07.1  Predict the coordinates without using a point-to-row key ----
# Panel B plots fold change against the log FDR. Panel C
# plots reported concentration against fold change. The
# page coordinate increases downwards, hence the negative y.
components <- list()
for (tag in names(panels)) {
  points <- panels[[tag]]
  source <- if (tag=="B") report else report[FDR<=.05]
  x <- if (tag=="B") source$Fold else source$Conc
  y <- if (tag=="B") array_from_file(np$log10(source$FDR)) else -source$Fold
  observed <- as.matrix(points[,.(x,y)])
  a <- axis_fit(x,points$x)
  b <- axis_fit(y,points$y)
  predicted <- cbind(a$value,b$value)
  significant <- source$FDR<=.05
  color <- points$fill==magenta
  stopifnot(sum(significant)==802L,sum(color)==802L)
  calibrate <- data.table(panel=tag,n=nrow(source),n_sig=sum(significant),
    x_offset=a$offset,x_scale=a$slope,y_offset=b$offset,y_scale=b$slope,max_sorted_x=a$error,max_sorted_y=b$error)
  saveRDS(list(data=source,predicted=predicted,observed=observed,points=points,
       significant=significant,color=color,axes=calibrate),file.path(out,paste0("symbols_",tag,".rds")))

  # 29md07.2  Test components separately within the two colors ----
  # Stop when every row has a distinct valid symbol. Keep the
  # first best match if a full assignment is impossible.
  records <- list()
  best <- NULL
  for (tol in tolerances) {
    assigned <- integer(nrow(source))
    for (status in c(TRUE,FALSE)) {
      rows <- which(significant==status)
      columns <- which(color==status)
      if (!length(rows)) next
      fit <- component_matching(predicted[rows,,drop=FALSE],observed[columns,,drop=FALSE],tol)
      ok <- fit$assigned>0L
      assigned[rows[ok]] <- columns[fit$assigned[ok]]
      components[[length(components)+1L]] <- cbind(panel=tag,significant=status,tolerance=tol,fit$summary)
    }
    use <- assigned>0L
    gap <- point_distance(predicted[use,,drop=FALSE],observed[assigned[use],,drop=FALSE])
    stopifnot(!anyDuplicated(assigned[use]),max(c(0,gap))<=tol+1e-9)
    records[[length(records)+1L]] <- cbind(calibrate,tolerance=tol,matched=sum(use),
                                    max_error=max(c(0,gap)),all_reconstructed=all(use))
    if (is.null(best) || sum(use)>sum(best>0L)) best <- assigned
    if (all(use)) break
  }
  summary <- rbindlist(records)
  print(summary)
  best[best==0L] <- NA_integer_
  mapped <- cbind(source,x=predicted[,1L],y=predicted[,2L],matched=!is.na(best),
     observed_x=observed[best,1L],observed_y=observed[best,2L],j=points$j[best],
     residual=point_distance(predicted,observed[best,,drop=FALSE]))
  prefix <- file.path(out,paste0("figure_",tag,"_ordered_"))
  write_precise(summary,paste0(prefix,"geometry.tsv"))
  write_precise(mapped,paste0(prefix,"points.tsv.gz"))
}
write_precise(rbindlist(components),file.path(out,"symbol_components.tsv.gz"))

# 29md07.3  Compare panel C against the independently printed tick positions ----
labels <- fread(file.path(out,"figure_s5_labels.tsv"),dec=".")
ticks <- labels[between(y0,375,377) & x0<225]
numbers <- as.numeric(ticks$word)
stopifnot(setequal(numbers,c(0,5,10,15)))
calibration <- lm.fit(cbind(1,numbers),(ticks$x0+ticks$x1)/2)$coefficients
projected <- (panels$C$x-calibration[1L])/calibration[2L]
observations <- report[FDR<=.05,Conc]
hypotheses <- list(Conc=observations,Conc_to_log10=observations*log10(2))
diagnostic <- rbindlist(lapply(names(hypotheses),function(name) {
  err <- sort(projected)-sort(hypotheses[[name]])
  data.table(axis=name,n=length(err),offset=calibration[1L],slope=calibration[2L],
          data_offset=a$offset,data_slope=a$slope,median_error=median(err),max_abs=max(abs(err)),
          rms=sqrt(mean(err^2)))
}))
print(diagnostic)
write_precise(diagnostic,file.path(out,"figure_C_axis_check.tsv"))
cat("Saved symbol correspondence in",out,"\n")
