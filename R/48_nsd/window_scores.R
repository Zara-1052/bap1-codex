# 48_nsd/window_scores.R
# Assay data have one score per biological group. Chromosome
# omission intervals describe location sensitivity on these tracks.
nsd_measures <- c("raw","binary","forward","reverse","positive","partial","known_three","low","high")
nsd_scores <- c(paste0("ncwt_",nsd_measures),paste0("ncko_",nsd_measures))
nsd_fields <- c("n","shared","gc_pc","normal_p12","normal_adult",nsd_scores)
folds <- c("11","12","21","22")

# The two inclusive groups overlap. KR and Ac explicitly remove the
# overlap. Background requires neither increase and no acetylation loss.
mark_groups <- function(x) {
  both <- x$flag_both
  loss <- x$flag_ac_loss
  list(all=rep(TRUE,nrow(x)),both=both,ac_loss=loss,overlap=both & loss,
       KR=both & !loss,Ac=loss & !both,background=x$flag_neither & !loss)
}
trajectory_groups <- function(x) {
  p12 <- floor(x$normal_p12/5)
  adult <- floor(x$normal_adult/5)
  stopifnot(all(p12 %in% 0:20),all(adult %in% 0:20))
  trajectory <- 21L*p12+adult
  density <- findInterval(x$n,c(7L,10L,15L))
  # gc counts bases across 500 bp. Twenty-five bases give a five-point bin.
  joint <- (21L*trajectory+floor(x$gc/25))*4L+density
  list(unweighted=rep(0L,nrow(x)),trajectory=trajectory,trajectory_sequence=joint)
}

# Give both arms the smaller of their two stratum counts and
# divide its mass equally among contributing windows in that arm.
balance_windows <- function(left,right,cell) {
  n <- max(cell)+1L
  counts <- cbind(tabulate(cell[left]+1L,n),tabulate(cell[right]+1L,n))
  common <- pmin(counts[,1],counts[,2])
  if (sum(common)==0L) stop("No common strata")
  weights <- matrix(0,length(cell),2L)
  for (i in 1:2) {
    take <- which(list(left,right)[[i]])
    j <- cell[take]+1L
    weights[take,i] <- common[j]/counts[j,i]
    observed <- rowsum(weights[,i],cell)
    stopifnot(max(abs(observed[,1]-common[as.integer(rownames(observed))+1L]))<1e-8)
  }
  weights
}

# An arm contains one value per eligible 500 bp window. The
# missing-contributor bound uses opposite extremes in the two groups.
arm_scores <- function(x,weights,label) {
  i <- which(weights>0)
  if (length(i)<2) stop("Insufficient sites in ",label)
  p <- weights[i]/sum(weights[i])
  d <- x[i, ,drop=FALSE]
  values <- as.matrix(d[nsd_fields])
  stopifnot(all(is.finite(values)),all(is.finite(p)))
  means <- setNames(as.numeric(crossprod(p,values)),nsd_fields)
  change <- setNames(means[paste0("ncko_",nsd_measures)]-means[paste0("ncwt_",nsd_measures)],
                     paste0("change_",nsd_measures))
  delta <- d$ncko_raw-d$ncwt_raw
  effect <- sum(p*delta)
  stopifnot(abs(effect-change["change_raw"])<1e-10)
  # Keep every chromosome in the jackknife, even a chromosome
  # that contributes no regions to this particular group.
  chr <- match(d$chrom,paste0("chr",1:19))
  stopifnot(!anyNA(chr))
  totals <- matrix(0,19,2)
  sums <- rowsum(cbind(p*delta,p),chr)
  totals[as.integer(rownames(sums)), ] <- sums
  omit <- (effect-totals[,1])/(1-totals[,2])
  stopifnot(all(is.finite(omit)),abs(omit[1]-weighted.mean(delta[chr!=1],p[chr!=1]))<1e-10)
  result <- data.frame(label,windows=length(i),dyads=sum(d$shared),ess=1/sum(p^2),max_weight=max(p),
       score_lower=sum(delta<0),score_equal=sum(delta==0),score_higher=sum(delta>0),
       as.list(means),as.list(change),adverse_low=unname(means["ncko_low"]-means["ncwt_high"]),
       adverse_high=unname(means["ncko_high"]-means["ncwt_low"]))
  list(summary=result,omitted=omit,weights=data.frame(site=i-1L,weight=p))
}
score_interval <- function(point,omit) {
  half <- qt(.975,18)*sqrt(18/19*sum((omit-mean(omit))^2))
  data.frame(lo=point-half,hi=point+half,omit_min=min(omit),omit_max=max(omit))
}
contrast_scores <- function(x,w,left,right,parameters) {
  a <- arm_scores(x,w[,1],left)
  b <- arm_scores(x,w[,2],right)
  fields <- c(nsd_fields,paste0("change_",nsd_measures))
  contrast <- a$summary[fields]-b$summary[fields]
  contrast$adverse_low <- a$summary$adverse_low-b$summary$adverse_high
  contrast$adverse_high <- a$summary$adverse_high-b$summary$adverse_low
  main <- data.frame(parameters,left,right,contrast,score_interval(contrast$change_raw,a$omitted-b$omitted))
  sides <- c("left","right")
  obs <- list(a,b)
  arms <- list()
  for (j in 1:2) {
    z <- obs[[j]]
    for (field in c("windows","ess","dyads","change_raw"))
      main[[paste0(sides[j],"_",field)]] <- z$summary[[field]]
    arms[[j]] <- data.frame(parameters,left,right,side=sides[j],z$summary,
                            score_interval(z$summary$change_raw,z$omitted))
  }
  list(estimate=main,arms=dplyr::bind_rows(arms),omitted=cbind(left=a$omitted,right=b$omitted),
       left=a$weights,right=b$weights)
}
