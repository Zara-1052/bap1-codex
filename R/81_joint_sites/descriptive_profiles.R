# 81_joint_sites/descriptive_profiles.R
# For each genotype, keep the pool measurements separate until the
# region average has been calculated. Ratios of those averages need
# not equal the average of ratios over CpGs or selected intervals.
source("81_joint_sites/selected_panel.R")
element_masks <- c("main","distal","promoter","single","one_peak","strict","multi","full")
screen_fields <- c("hold_ub","hold_ac","base_ub","base_ac","early_ub","early_ac","P12_ub","P12_ac")
# Retain selections in the original order. A column is a biological
# group in one date split. Each nonzero entry denotes one chosen peak.
split_membership <- function(s,masks,mask,spec,classes=response_classes) {
  flag <- masks[[mask]][s$ref+1L] & s[[spec]] %in% classes
  chosen <- which(flag)
  id <- paste(s$split[chosen],s[[spec]][chosen])
  k <- !duplicated(id)
  codes <- data.frame(split=s$split[chosen][k],group=s[[spec]][chosen][k])
  codes <- codes[order(codes$split,codes$group,method="radix"), ]
  code <- match(id,paste(codes$split,codes$group))
  selected <- s$ref[chosen]+1L
  stopifnot(!anyNA(code),all(masks$row[selected]==selected-1L))
  counts <- tabulate(code,nrow(codes))
  incidence <- Matrix::sparseMatrix(i=selected,j=code,x=1,dims=c(nrow(masks),nrow(codes)))
  stopifnot(all(incidence@x==1))
  list(codes=data.frame(codes,n=counts,mask,spec,row.names=NULL),chosen=chosen,code=code,incidence=incidence)
}
# In the four-pool case j counts from zero within the age and genotype.
# For old matched windows one pool at each age has a weight assignment.
pool_columns <- function(x,early=0:3,adult=0:3) {
  y <- list()
  for (stage in c("P12","adult")) {
    base <- if (stage=="P12") 0L else 8L
    ids <- if (stage=="P12") early else adult
    for (field in c("M","H","T")) for (j in ids) {
      prefix <- paste(stage,field,sep="_")
      y[[paste0(prefix,"_c",j)]] <- x[[paste0(field,base+j)]]
      y[[paste0(prefix,"_m",j)]] <- x[[paste0(field,base+j+4L)]]
    }
  }
  for (context in panel_contexts) for (gt in c("ctrl","mut")) {
    key <- paste(context,gt,sep="_")
    y[[key]] <- x[[key]]
  }
  as.matrix(as.data.frame(y))
}
# A zero typed amount leaves H/(M+H) undefined. Preserve the failed
# groups for 81g and check denominators after applying the screen.
typed_minimum <- function(y) {
  names <- grep("^(P12|adult)_M_",colnames(y),value=TRUE)
  total <- y[,names,drop=FALSE]+y[,sub("_M_","_H_",names),drop=FALSE]
  apply(total,1,min)
}
summarize_pools <- function(y) {
  result <- list()
  for (stage in c("P12","adult")) {
    ids <- (0:3)[paste0(stage,"_M_c",0:3) %in% colnames(y)]
    observations <- function(mark,gt) y[,paste0(stage,"_",mark,"_",gt,ids),drop=FALSE]
    for (mark in c("M","H","T","share")) {
      name <- paste(stage,mark,sep="_")
      level <- function(gt) {
        if (mark!="share") return(observations(mark,gt))
        h <- observations("H",gt)
        typed <- h+observations("M",gt)
        if (min(typed)<=0) stop("No typed modified CG for ",stage," ",gt," at row ",which(typed<=0)[1])
        100*h/typed
      }
      control <- level("c")
      mutant <- level("m")
      result[[paste0(name,"_c")]] <- rowMeans(control)
      result[[paste0(name,"_m")]] <- rowMeans(mutant)
      result[[name]] <- rowMeans(mutant-control)
      for (i in seq_along(ids)) result[[paste0(name,"_",ids[i])]] <- mutant[,i]-control[,i]
    }
  }
  for (context in panel_contexts) {
    control <- y[,paste0(context,"_ctrl")]
    mutant <- y[,paste0(context,"_mut")]
    result[[context]] <- mutant-control
    result[[paste0(context,"_c")]] <- control
    result[[paste0(context,"_m")]] <- mutant
  }
  as.data.frame(result,row.names=NULL)
}
# Mean over contributing splits or assignments. Some held-out columns
# exist only in the assignments that name that particular pool.
aggregate_profiles <- function(x,keys,exclude) {
  id <- do.call(paste,x[keys])
  unique_rows <- !duplicated(id)
  group <- match(id,id[unique_rows])
  numeric <- as.matrix(x[setdiff(names(x),c(keys,exclude))])
  stopifnot(is.numeric(numeric))
  valid <- is.finite(numeric)
  numeric[!valid] <- 0
  totals <- rowsum(numeric,group)
  n <- rowsum(valid*1L,group)
  data.frame(x[unique_rows,keys],totals/ifelse(n>0,n,NA_integer_),row.names=NULL)
}
