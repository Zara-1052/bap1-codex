# 29_sides/label_responses.R
# The two assignment arms at the center are different sites. For a
# flank comparison, the arms hold masses on opposite directions.
source("29_sides/oriented_me3.R")
center_outcomes <- function(scale,d) {
  if (scale=="plot") {
    panels <- readRDS("29_timing/tables/signals/plot.rds")$signal
    signal <- cbind(panels$P12$local,panels$adult$local)
    for (age in age_labels) {
      v <- signal_log(panels[[age]]$local)
      expected <- if (age=="P12") d$e_me3_d else d$me3_d
      stopifnot(all(abs(group_change(v)-expected)<1e-6))
    }
  } else {
    panels <- lapply(c("early","adult"),function(stage) {
      library <- fragment_panel(stage,d)
      count <- library$counts$map30_local
      sweep(count,2L,1e6/library$depth$map30,"*")
    })
    signal <- do.call(cbind,panels)
  }
  stopifnot(identical(rownames(signal),d$landmark))
  signal
}
response_vector <- function(fit,center,panel) {
  i <- fit$selected
  first <- fit$first
  second <- fit$second
  if (center) {
    h <- colSums(first*panel[i,])
    l <- colSums(second*panel[i,])
  } else {
    h <- colSums(first*panel$left[i,]+second*panel$right[i,])
    l <- colSums(second*panel$left[i,]+first*panel$right[i,])
  }
  stopifnot(min(h,l)>0)
  log2(h/l)
}
# Ties within 1e-8 count toward both inclusive ranks. The wholly
# balanced relabelings retain half of the original mutant samples.
rank_changes <- function(x,assay,field) {
  v <- x[[field]]
  measured <- v[x$original]
  midpoint <- max(x$retained_mutants)/2
  other <- v[x$retained_mutants==midpoint]
  stopifnot(length(measured)==1L,length(other)>0L,all(is.finite(v)))
  q <- as.numeric(quantile(other,c(.025,.975),type=7))
  data.table(reassigned=assay,quantity=field,observed=measured,n=length(v),
     le=sum(v<=measured+1e-8),ge=sum(v>=measured-1e-8),n_balanced=length(other),
     min_balanced=min(other),max_balanced=max(other),q025_balanced=q[1L],q975_balanced=q[2L])
}
