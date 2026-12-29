# 29_marker_signals/section_29ms17_balance_depth.R
# Does balancing control counts in one collection attenuate the correlation difference in the other?
# Unit    one long or short gene with high or low overlap weight, keeping all 19 chromosomes
# Inputs  29ms15 control counts, measured changes, reference fractions and RNA abundance
# Outputs 29_marker_signals/tables/size/ me1_size matches, fitted weights and support, plus chromosome distributions
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms17_balance_depth.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/repeatability.R")
out <- size_root
input <- readRDS(file.path(out,"size_input.rds"))
d <- input$genes
draws <- input$draws
populations <- list(expressed=d$expressed,all=d$co_measured)
methods <- c("raw","counts","extended")

# 29ms17.1  Specify the control measurements before looking at held changes ----
# Match the two marks jointly, adding squares, a cross-product
# and chromosome indicators. The extended model adds retained
# fraction and overlap, plus RNA only in expressed genes.
depth_design <- function(x,columns,panel,method) {
  if (method=="raw") return(matrix(numeric(),nrow(x),0L))
  design <- as.matrix(x[,columns,with=FALSE])
  if (method=="extended") {
    design <- cbind(design,fraction=x$fraction,overlap=as.numeric(x$overlapping_gene))
    if (panel=="expressed") design <- cbind(design,rna=log1p(x$baseMean))
  }
  squares <- design^2
  colnames(squares) <- paste0(colnames(design),"_sq")
  terms <- sort(unique(x$chrom),method="radix")[-1L]
  indicators <- 1*outer(x$chrom,terms,"==")
  colnames(indicators) <- terms
  cbind(design,squares,joint=design[,1L]*design[,2L],indicators)
}
held_association <- function(chrom,y,w) {
  cov <- block_moments(y,w,chrom,draws)
  list(pearson=correlation(cov,1,2),pooled_rank=correlation(cov,3,4),slope=cov[,1,2]/cov[,1,1])
}

# 29ms17.2  Reweight the groups and evaluate the unused half ----
# Here rank refers to position in the combined panel before the
# long and short populations are given different weights.
estimates <- supports <- weights <- failed <- distributions <- list()
for (panel in names(populations)) {
  keep <- populations[[panel]]
  g <- d[keep]
  for (assigned in c("A","B")) {
    held <- if (assigned=="A") "B" else "A"
    controls <- paste(c("me1_reads","adult_reads"),assigned,sep="_")
    columns <- paste(c("me1_delta","adult_delta"),held,sep="_")
    outcomes <- as.matrix(g[,..columns])
    y <- cbind(outcomes,apply(outcomes,2L,rank,ties.method="average"))
    for (method in methods) {
      tag <- data.table(panel=panel,assigned=assigned,readout=held,method=method)
      key <- cbind(tag,n=nrow(g),long=sum(g$long),short=sum(!g$long))
      x <- depth_design(g,controls,panel,method)
      fit <- tryCatch(overlap_weights(g$long,x),BalanceFailure=function(e)e)
      if (inherits(fit,"BalanceFailure")) {
        failed[[length(failed)+1L]] <- cbind(key,error=conditionMessage(fit))
        next
      }
      h <- fit$high
      l <- fit$low
      weights[[length(weights)+1L]] <- cbind(data.table(id=g$id,long=h,short=l),tag)
      support <- data.table(ess_long=1/sum(h^2),ess_short=1/sum(l^2),
          max_smd=max(c(0,abs(fit$balance$weighted_smd))),
          log2_reads_me1=sum((h-l)*g[[controls[1L]]]),log2_reads_me3=sum((h-l)*g[[controls[2L]]]),
          log2_held_me1=sum((h-l)*g[[paste0("me1_reads_",held)]]),
          log2_held_me3=sum((h-l)*g[[paste0("adult_reads_",held)]]),
          bp_long=sum(h*g$retained_bp),bp_short=sum(l*g$retained_bp))
      supports[[length(supports)+1L]] <- cbind(key,support)
      values <- list(long=held_association(g$chrom,y,h),short=held_association(g$chrom,y,l))
      values$difference <- Map(`-`,values$long,values$short)
      for (label in names(values)) for (metric in names(values[[label]])) {
        answer <- values[[label]][[metric]]
        estimates[[length(estimates)+1L]] <- cbind(key,size=label,size_interval(answer,metric))
        distributions[[paste(panel,assigned,method,label,metric)]] <- answer
      }
    }
  }
}
matches <- rbindlist(estimates)
missing <- if (length(failed)) rbindlist(failed) else
  data.table(panel=character(),assigned=character(),readout=character(),method=character(),
             n=integer(),long=integer(),short=integer(),error=character())
print(matches[panel=="expressed" & metric=="pearson" & size=="difference",
           .(method,assigned,readout,estimate,low,high)])
write_precise(matches,file.path(out,"me1_size_matches.tsv"))
write_precise(rbindlist(supports),file.path(out,"me1_size_support.tsv"))
write_precise(rbindlist(weights),file.path(out,"me1_size_weights.tsv.gz"))
write_precise(missing,file.path(out,"me1_size_matching_failed.tsv"))
saveRDS(distributions,file.path(out,"size_match_draws.rds"))
cat("Saved",nrow(matches),"matched comparisons in",out,"\n")
