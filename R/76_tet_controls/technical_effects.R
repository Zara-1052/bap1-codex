# 76_tet_controls/technical_effects.R
# Convert chromosome sums to mean levels, then to paired chemical
# contrasts. Coverage, regions and position occurrences remain
# fixed for all the estimators in a single comparison.
source("76_tet_controls/measurement_choices.R")
technical_input <- function() data.table::fread(file.path(control_tables,"technical_by_chrom.tsv.gz"),
    na.strings="NA",data.table=FALSE)
technical_keys <- c("control","mode","support","layer","weight","group")
split_technical <- function(x) split(x,x[technical_keys],drop=TRUE)

# Select measurements before filling unrepresented chromosomes with
# zero totals. A measurement missing on all original rows is unavailable
# in that comparison. The separate historical script reverses the order.
chromosome_matrix <- function(x,select_first=TRUE) {
  idx <- match(x$chrom,chromosomes)
  stopifnot(!anyNA(idx),!anyDuplicated(idx))
  fields <- setdiff(names(x),c(technical_keys,"chrom","window"))
  if (select_first) fields <- fields[colSums(!is.na(x[fields]))>0]
  full <- matrix(0,19L,length(fields),dimnames=list(chromosomes,fields))
  full[idx, ] <- as.matrix(x[fields])
  if (!select_first) full <- full[,colSums(!is.na(full))>0,drop=FALSE]
  if (select_first && anyNA(full)) stop("Partially missing signal at ",x$group[1]," ",x$mode[1])
  full
}

# A row of totals is a complete resample. Site weighting counts each
# occurrence within an interval. Region weighting uses a denominator
# of elements. The difference between controls uses the same support.
technical_rates <- function(x,draws,select_first=TRUE) {
  matrix <- chromosome_matrix(x,select_first)
  # Multiply one column at a time. Removing unrelated missing
  # columns must leave every draw of a common signal unchanged.
  totals <- vapply(colnames(matrix),function(name) drop(draws %*% matrix[,name]),numeric(nrow(draws)))
  site <- x$weight[1]=="site"
  den <- if (site) totals[,"n"] else totals[,"elements"]
  mean <- 100*(totals/ifelse(den>0,den,NA_real_))
  scores <- list()
  for (label in c("tk","wt")) {
    for (key in c(paste0(label,"_",c("m","s","h","clip","one")),
                  paste0("pub_",label,c("","_m")))) scores[[key]] <- mean[,key]
  }
  for (key in c("h","clip","one","m","s"))
    scores[[paste0("delta_",key)]] <- mean[,paste0("tk_",key)]-mean[,paste0("wt_",key)]
  scores$delta_pub <- mean[,"pub_tk"]-mean[,"pub_wt"]
  scores$delta_pub_m <- mean[,"pub_tk_m"]-mean[,"pub_wt_m"]
  scores$delta_bap <- mean[,"ba_change_h"]
  scores$d_clip_minus_signed <- scores$delta_clip-scores$delta_h
  scores$d_pub_minus_clip <- scores$delta_pub-scores$delta_clip
  scores$d_pub_minus_signed <- scores$delta_pub-scores$delta_h
  separate <- "mean_h" %in% colnames(mean)
  if (separate) {
    for (label in c("wt1","wt2","mean")) {
      for (key in paste0(label,"_",c("m","s","h","clip"))) scores[[key]] <- mean[,key]
      for (mark in c("h","clip")) {
        delta <- mean[,paste0("tk_",mark)]-mean[,paste(label,mark,sep="_")]
        scores[[paste("delta",mark,label,sep="_")]] <- delta
      }
    }
    scores$delta_clip_after <- mean[,"tk_clip"]-mean[,"mean_after_clip"]
    scores$wt2_minus_wt1_h <- mean[,"wt2_h"]-mean[,"wt1_h"]
  }
  if ("repeated_tk_h" %in% colnames(mean)) {
    scores$delta_h_incl_duplicates <- mean[,"repeated_tk_h"]-mean[,"repeated_wt_h"]
    scores$delta_clip_incl_duplicates <- mean[,"repeated_tk_clip"]-mean[,"repeated_wt_clip"]
  }

  # To ask about molecules, sum counts directly. In a pooled or
  # single-control comparison ref already contains the entire control.
  # The old table called this slot wt1 even for a pooled reference.
  if (site) {
    level <- function(label) {
      numerator <- rowSums(totals[,paste0("reads_",label,"_C"),drop=FALSE])
      denominator <- rowSums(totals[,paste0("reads_",label,"_n"),drop=FALSE])
      100*numerator/ifelse(denominator>0,denominator,NA_real_)
    }
    control <- if (separate) c("wt1","wt2") else if (select_first) "ref" else "wt1"
    scores$read_weighted <- level("tkBs")-level("tkOx")-level(paste0(control,"Bs"))+level(paste0(control,"Ox"))
  }
  list(values=do.call(cbind,scores),n=totals[1,"n"],regions=totals[1,"elements"],
       blocks=sum(matrix[,"elements"]>0))
}
# A center can have fewer sites than its flanks but the same set
# of contributing anchors is required. For the difference report
# the smaller occurrence count, as in the earlier comparison.
add_spatial <- function(windows) {
  if (all(c("core","flank") %in% names(windows))) {
    a <- windows$core
    b <- windows$flank
    stopifnot(a$regions==b$regions,identical(colnames(a$values),colnames(b$values)))
    windows$spatial <- list(values=a$values-b$values,n=min(a$n,b$n),regions=a$regions,blocks=a$blocks)
  }
  windows
}
# The technical summary omits nonfinite draws when forming a
# quantile, and suppresses all intervals below ten chromosomes.
technical_intervals <- function(fit) {
  x <- fit$values
  limits <- matrix(NA_real_,ncol(x),2L)
  # Evaluate each column in isolation. The quantile arithmetic
  # should be unchanged if an unrelated column has no finite draws.
  if (fit$blocks>=10L) {
    for (j in seq_len(ncol(x))) limits[j, ] <- quantile(x[-1,j],c(.025,.975),
                                                type=7L,na.rm=TRUE,names=FALSE)
  }
  data.frame(n=unname(fit$n),regions=unname(fit$regions),blocks=fit$blocks,signal=colnames(x),
             estimate=x[1, ],lo=limits[,1],hi=limits[,2],row.names=NULL)
}
technical_contrasts <- function(input,draws,select_first=TRUE) {
  result <- list()
  for (rows in split_technical(input)) {
    labels <- as.list(rows[1,technical_keys])
    windows <- lapply(split(rows,rows$window),technical_rates,draws=draws,select_first=select_first)
    windows <- add_spatial(windows)
    for (win in names(windows)) {
      fit <- windows[[win]]
      if (fit$regions<15L) next
      key <- paste(c(unlist(labels),win),collapse=" ")
      result[[key]] <- data.frame(labels,window=win,technical_intervals(fit))
    }
  }
  dplyr::bind_rows(result)
}
