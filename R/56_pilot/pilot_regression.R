# 56_pilot/pilot_regression.R
# Reassemble measurements for one mode and group. A chromosome with
# no observations has zero sufficient statistics. Every deletion omits
# that chromosome in all four mice before fitting a genotype contrast.
source("56_pilot/pilot_moments.R")
screen_suffix <- function(group) if (group %in% pilot_groups) c("1","2") else "0"
read_products <- function() {
  blocks <- setNames(lapply(autosomes,function(chr) {
    d <- readRDS(file.path(pilot_products,paste0(chr,".rds")))
    d$rows <- NULL
    d
  }),autosomes)
  blocks
}
# For the two P20 definitions, replace only windows changed by restoring
# the final annotated base. All other groups keep their primary support.
assemble_products <- function(blocks,mode,group,full_end=FALSE) {
  screens <- screen_suffix(group)
  dimensions <- list(c("full",autosomes),screens,pilot_ids)
  new_array <- function(first,second) {
    axes <- c(list(first,second),dimensions)
    array(0,lengths(axes),dimnames=axes)
  }
  model <- new_array(pilot_features,c(pilot_features,pilot_endpoints))
  measures <- new_array(pilot_signals,pilot_summary_fields)
  for (chr in autosomes) {
    record <- blocks[[chr]]
    tab <- record$labels
    i <- which(tab$mode==mode & tab$group==group)
    for (k in i) {
      mouse <- tab$sample[k]
      early <- substr(tab$screen[k],1,1)
      model[,,chr,early,mouse] <- record$matrix[,,k]
      measures[,,chr,early,mouse] <- record$signed[,,k]
    }
    if (full_end && group %in% c("P20_high","P20_low")) {
      for (mouse in pilot_ids) {
        match <- record$alternatives[[paste(mouse,mode,group)]]
        if (is.null(match)) next
        if (is.null(match$result)) {
          model[,,chr,"0",mouse] <- 0
          measures[,,chr,"0",mouse] <- 0
        } else {
          model[,,chr,"0",mouse] <- match$result$matrix
          measures[,,chr,"0",mouse] <- match$result$signed
        }
      }
    }
  }
  omissions <- function(x) {
    x[,,1,,] <- apply(x,c(1,2,4,5),sum)
    for (k in 2:20) x[,,k,,] <- x[,,1,,]-x[,,k,,]
    x
  }
  list(matrix=omissions(model),signed=omissions(measures))
}
# The first row is the ordinary outcome mean. The next two regress
# on just one score with an intercept. The final seven are the joint
# model. Marginal slopes are covariance divided by variance.
fit_pilot <- function(gram) {
  across <- gram[,pilot_features]
  response <- gram[,pilot_endpoints]
  if (!is.finite(kappa(across,exact=TRUE)) || kappa(across,exact=TRUE)>1e4)
     stop("Weak joint design, inspect the corresponding omitted chromosome")
  b <- solve(across,response)
  mean <- response[1,]/across[1,1]
  marginal <- function(name) {
    variance <- across[name,name]-across[1,name]^2/across[1,1]
    (response[name,]-across[1,name]*mean)/variance
  }
  stopifnot(max(abs(across%*%b-response))<1e-6)
  rbind(signed=mean,marginal_A=marginal("A"),marginal_TM=marginal("TM"),b)
}

# One result per fitted model or direct score class. The support check
# includes the full genome and every chromosome omission in every mouse.
estimate_pilot <- function(blocks,mode,group,full_end=FALSE) {
  sums <- assemble_products(blocks,mode,group,full_end)
  fields <- if (mode %in% paired_only) setdiff(pilot_endpoints,external_terms) else pilot_endpoints
  screens <- screen_suffix(group)
  issues <- estimates <- list()
  for (class_name in pilot_signals) {
    n <- sums$signed[class_name,"n",,,,drop=FALSE]
    dim(n) <- c(20L,length(screens),4L)
    dimnames(n) <- list(c("full",autosomes),screens,pilot_ids)
    sizes <- apply(n,3,min)
    if (min(sizes)<30) {
      issues[[class_name]] <- data.frame(mode,group,class_name,t(sizes),why="fewer than 30 on an omission")
      if (min(sizes)==0 || class_name=="all") next
    }
    metrics <- if (class_name=="all") pilot_terms else "gap"
    design <- expand.grid(response=fields,metric=metrics,stringsAsFactors=FALSE)
    values <- array(NA_real_,c(nrow(design),20L,length(screens),4L))
    counts <- NULL
    if (class_name=="all") {
      for (j in 1:4) for (s in seq_along(screens)) for (k in 1:20) {
        fit <- fit_pilot(sums$matrix[,,k,s,j])
        values[,k,s,j] <- as.vector(t(fit[,fields]))
        empirical <- sums$signed[1,fields,k,s,j]/n[k,s,j]
        stopifnot(max(abs(fit["signed",fields]-empirical))<1e-8)
      }
    } else {
      raw <- sums$signed[class_name,fields,,,,drop=FALSE]
      dim(raw) <- dim(values)
      values <- sweep(raw,c(2,3,4),n,"/")
      counts <- sums$signed[class_name,c("higher","lower","tied","plus"),1,,,drop=FALSE]
      dim(counts) <- c(4L,length(screens),4L)
    }
    if ("pilot_7" %in% fields) {
      item <- function(name) values[design$response==name,,,]
      stopifnot(max(abs(item("pilot_7")-item("pilot")+item("reference7")))<1e-7)
    }
    estimates[[class_name]] <- list(design=design,n=n,values=values,counts=counts)
  }
  list(mode=mode,group=group,estimates=estimates,issues=dplyr::bind_rows(issues))
}
