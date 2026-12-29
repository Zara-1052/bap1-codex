# 84_spatial_recount/scale_choices.R
# Evaluate within-date averages on the linear and logarithmic scales.
source("84_spatial_recount/recount_design.R")
central_bands <- c("core","mid","outer")
screen_methods <- c("depth","plot","geo","plot_geo")
read_support <- function() {
  x <- read.delim(file.path(audit_tables,"support.tsv.gz"))
  x$row <- seq_len(nrow(x))-1L
  x
}
# Within a date a genotype may contribute one or several libraries.
# Use explicit arithmetic means. log_values uses the vector logarithm
# of the source study to preserve the last bits of the design matrix.
mean_library <- function(x) Reduce("+",x)/length(x)
mean_after_log <- function(x) mean_library(lapply(x,log_values))
signal_by_date <- function(data,meta,multiplier,zone) {
  signals <- screens <- list()
  keys <- paste(meta$stage,meta$mark,meta$gt,sep="_")
  for (label in unique(keys)) {
    m <- meta[keys==label, ]
    stopifnot(length(unique(m$kind))==1L)
    values <- lapply(seq_len(nrow(m)),function(j) {
      x <- as.numeric(data[[m$name[j]]])
      if (m$kind[j]=="count") (x+.5)*1e6/m$lib[j] else x+.05
    })
    signals[[paste(zone,label,sep="_")]] <- log_values(mean_library(values))
    mark <- m$mark[1]
    if (m$stage[1]!="adult" || !mark %in% c("ub","ac")) next
    for (day in unique(m$collection)) {
      use <- which(m$collection==day)
      part <- values[use]
      key <- paste(mark,day,m$gt[1],sep="_")
      linear <- log_values(mean_library(part))
      signals[[paste(zone,key,sep="_")]] <- linear
      if (zone!="full") next
      scaled <- Map("*",part,multiplier[m$name[use]])
      screens[[paste0("depth_",key)]] <- linear
      screens[[paste0("plot_",key)]] <- log_values(mean_library(scaled))
      screens[[paste0("geo_",key)]] <- mean_after_log(part)
      screens[[paste0("plot_geo_",key)]] <- mean_after_log(scaled)
    }
  }
  list(signal=signals,screen=screens)
}

# Average date-specific mutant minus control log2 changes. The eligible
# universe for percentile boundaries includes all sufficient-count
# peaks, even those that will fail the DNA or spatial filters.
nominate <- function(x,method,dates,eligible) {
  score <- function(mark) {
    effects <- lapply(dates[[mark]],function(day) {
      key <- paste(method,mark,day,sep="_")
      x[[paste0(key,"_mut")]]-x[[paste0(key,"_ctrl")]]
    })
    mean_library(effects)[eligible]
  }
  data.frame(row=which(eligible)-1L,u=score("ub"),a=score("ac"))
}
assign_responses <- function(d,rule) {
  u <- d$u
  a <- d$a
  if (rule=="group") {
    big_u <- u>=.5
    big_a <- a<= -.5
    small_u <- abs(u)<.15
    small_a <- abs(a)<.15
  } else {
    qu <- quantile(u,c(.3,.6,.7),names=FALSE,type=7)
    qa <- quantile(a,c(.3,.4,.7),names=FALSE,type=7)
    big_u <- u>=qu[3]
    big_a <- a<=qa[1]
    small_u <- u>qu[1] & u<=qu[2]
    small_a <- a>qa[2] & a<=qa[3]
  }
  label <- rep("other",length(u))
  label[small_u & small_a] <- "neither"
  label[big_u & small_a] <- "U"
  label[small_u & big_a] <- "A"
  label[big_u & big_a] <- "both"
  label
}
