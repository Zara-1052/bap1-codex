# 59_masking/paired_signals.R
# Counts in the 500 bp DNA tile, its centered 1 kb neighborhood,
# and the remaining 3 kb of two flanking arms, all in library order.
source("59_masking/fragment_positions.R")
source("45_acquisition/genomic_intervals.R")
response_panel <- function() readRDS("45_acquisition/tables/full_panel.rds")
paired_frames <- function(samples) {
  data <- lapply(seq_len(nrow(samples)),function(i) fragment_counts(samples[i, ]))
  depth <- do.call(rbind,lapply(data,"[[","totals"))
  rownames(depth) <- samples$run
  frames <- simplify2array(lapply(data,"[[","frame"),higher=TRUE)
  dimnames(frames) <- list(NULL,mask_bands,mask_rules,samples$run)
  stopifnot(all(depth>0L),nrow(depth)==nrow(samples))
  list(roster=samples,depth=depth,counts=frames)
}

# The groups are fixed at the original reference calls. Each of the
# four disjoint normal pool splits defines a different set of sites.
# The two sex-specific calibrated weights each supply half the mass.
fixed_groups <- function(panel,weights) {
  choices <- list()
  for (split in c("11","12","21","22")) {
    gain <- panel[[paste0("gain",split)]]
    loss <- panel[[paste0("loss",split)]]
    kr <- panel$flag_both & !panel$flag_ac_loss
    ac <- panel$flag_ac_loss & !panel$flag_both
    flags <- list(gain=gain,loss=loss,KR=gain & kr,Ac=gain & ac,
          remaining=gain & !panel$flag_both & !panel$flag_ac_loss,
          KR_distal=gain & kr & panel$distal,Ac_distal=gain & ac & panel$distal)
    stopifnot(all(vapply(flags,sum,0.0)>500))
    selected <- lapply(flags,function(use) as.numeric(use)/sum(use))
    d <- weights[paste0(weights$early,weights$adult)==split, ]
    for (arm in c("case","other")) {
      group <- if (arm=="case") "KR" else "Ac"
      held <- d[d$arm==arm, ]
      i <- held$site+1L
      stopifnot(length(unique(held$test_sex))==2L,
         all(abs(tapply(held$weight,held$test_sex,sum)-1)<1e-8),
         all(flags[[group]][i]),all(panel$chrom[i]==held$chrom),all(panel$start[i]==held$start))
      partial <- rowsum(held$weight/2,i,reorder=FALSE)
      w <- numeric(nrow(panel))
      w[as.integer(rownames(partial))] <- partial[,1]
      selected[[paste0(group,"_balance")]] <- w
    }
    choices[[split]] <- selected
  }
  choices
}
# Normalize for the number of fragments retained under this filter.
# The offset is applied after converting to CPM per kb. In a study
# of normal animals, the before and after labels mean P12 and P94.
window_changes <- function(data,band,rule,offset=.25) {
  n <- nrow(data$roster)%/%2L
  size <- c(central=500,near=1000,flank=3000)[[band]]
  count <- data$counts[,band,rule, ]
  denominator <- data$depth[,rule]
  cpm <- sweep(count*(1000/size),2L,1e6/denominator,"*")
  before <- rowMeans(cpm[,seq_len(n),drop=FALSE])
  after <- rowMeans(cpm[,n+seq_len(n),drop=FALSE])
  logFC <- log2((after+offset)/(before+offset))
  log <- log2(cpm+offset)
  mean_log <- rowMeans(log[,n+seq_len(n),drop=FALSE])-rowMeans(log[,seq_len(n),drop=FALSE])
  coverage <- rowSums(count)
  support <- data.frame(ctrl=before,mut=after,logFC,mean_log,coverage)
  list(count=count,cpm=cpm,denominator=denominator,summary=support,covered=coverage>=3L*n)
}
# Leave out one whole chromosome at a time. Hold the assays and
# previously estimated window weights fixed, and renormalize within
# the remaining chromosomes before taking the aggregate log ratio.
window_omissions <- function(x,rows,w,chr,offset=.25) {
  y <- x$summary[rows, ]
  covered <- x$covered[rows]
  increase <- y$logFC>.5
  decrease <- y$logFC< -.5
  observations <- cbind(weight=1,before_cpm=y$ctrl,after_cpm=y$mut,
            log_ratio=y$logFC,mean_log=y$mean_log,increase=increase,decrease=decrease,
            at_least_3=covered,screen_gain=covered & increase,screen_loss=covered & decrease)
  blocks <- matrix(0,19L,ncol(observations),dimnames=list(autosomes,colnames(observations)))
  numerator <- rowsum(observations*w,chr[rows])
  blocks[rownames(numerator), ] <- numerator
  total <- jack_totals(blocks)
  stopifnot(abs(total[1,1]-1)<1e-6,min(total[,1])>0)
  estimates <- total[,-1,drop=FALSE]/total[,1]
  aggregate <- log2((estimates[,"after_cpm"]+offset)/(estimates[,"before_cpm"]+offset))
  cbind(estimates,aggregate)
}
# Equal chromosomes are not assumed. Combine the same omissions
# within a split across group, study and reference differences.
contrasts_by_index <- function(scores) {
  pairs <- list(c("KR_balance","Ac_balance"),c("KR","Ac"),c("KR_distal","Ac_distal"),c("gain","loss"))
  out <- list()
  for (key in names(scores)) {
    values <- scores[[key]]
    stopifnot(length(values)==4L)
    out[[key]] <- Reduce(`+`,values)/4
  }
  for (key in names(out)) {
    parts <- strsplit(key," ",fixed=TRUE)[[1]]
    for (pair in pairs) {
      if (parts[4]!=pair[1]) next
      alternate <- paste(c(parts[1:3],pair[2]),collapse=" ")
      contrast <- paste(c(parts[1:3],paste(pair,collapse="_minus_")),collapse=" ")
      out[[contrast]] <- out[[key]]-out[[alternate]]
    }
  }
  for (key in names(out)[startsWith(names(out),"full ")]) {
    lab <- sub("^full ","lab ",key)
    contrast <- sub("^full ","full_minus_lab ",key)
    out[[contrast]] <- out[[key]]-out[[lab]]
  }
  out
}
