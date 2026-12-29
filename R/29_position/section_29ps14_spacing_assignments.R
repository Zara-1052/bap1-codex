# 29_position/section_29ps14_spacing_assignments.R
# Does the switch in selected positions come from score spacing or from equalizing library distributions?
# Unit    a common gene in a K36 selection split and score transformation
# Inputs  29ps09 positive blocks and 29ps10 common assignments
# Outputs 29_position/tables/exposure/ position_spacing transformed inputs, ties, assignments and weights
# From research/R in mariner_env run
# Rscript 29_position/section_29ps14_spacing_assignments.R

library(data.table)
setDTthreads(1L)
source("29_position/spacing.R")
out <- scale_root
input <- readRDS(file.path(out,"positive_blocks.rds"))
prior <- readRDS(paste0(scale_file(),"pairs.rds"))
genes <- unique(prior$id)
d <- input$d
v <- input$measurements$usual
ranked <- apply(v,2L,mid_percentile)
plans <- k36_roles()
stopifnot(length(genes)==1449L,nrow(v)==11507L)

# 29ps14.1  Compare raw, pooled-rank, equal-distribution and rank scales ----
# Map a library's own percentiles to the pooled log distribution
# to change only its marginal distribution. Rank all four columns
# together to change the spacing while keeping the differences
# in distribution between libraries.
first <- c(plans[[1L]]$selected,6L+plans[[1L]]$selected)
example <- convert_spacing(v[,first])
display <- rbindlist(lapply(names(example),function(name)
  cbind(d[,.(id,block)],method=name,score=example[[name]][,1L])))
print(display[block %in% d$block[1:3]])
write_precise(display,file.path(out,"spacing_first_library.tsv.gz"))

# 29ps14.2  Resolve ties on a common set of genes ----
# Each K36 selection uses two samples per genotype. Recover
# the two previously used choices before removing any new tie.
runs <- ties <- sample_info <- list()
for (j in seq_along(plans)) {
  plan <- plans[[j]]
  stopifnot(identical(sort(unlist(plan,use.names=FALSE)),1:6))
  selected <- c(plan$selected,6L+plan$selected)
  values <- convert_spacing(v[,selected])
  stopifnot(all(values$rank==ranked[,selected]))
  for (name in names(values)) {
    y <- values[[name]]
    score <- rowMeans(y[,3:4])-rowMeans(y[,1:2])
    scores <- data.table(id=d$id,position=seq_len(nrow(d)),change=rounded_change(score))
    z <- scores[,.(h=position[which.max(change)],l=position[which.min(change)]),by=id]
    z <- z[match(genes,id)]
    stopifnot(identical(z$id,genes))
    same <- z$h==z$l
    if (any(same)) ties[[length(ties)+1L]] <- data.table(method=name,split=j-1L,id=z$id[same])
    if (name %in% c("usual","rank")) {
      previous <- prior[split==j-1L & method==name]
      stopifnot(identical(z$id,previous$id),all(d$block[z$h]==previous$high & d$block[z$l]==previous$low))
    }
    sample_info[[length(sample_info)+1L]] <- data.table(method=name,split=j-1L,n=nrow(y),
         maximum=max(y),minimum=min(y),amp_ctrl=mean(apply(y[,1:2],2L,amplitude)),
         amp_mut=mean(apply(y[,3:4],2L,amplitude)),min_change=min(score),max_change=max(score),ties=sum(same))
    runs[[length(runs)+1L]] <- list(index=j,label=name,selected=z)
  }
}
excluded <- rbindlist(ties)
if (!nrow(excluded)) excluded <- data.table(method=character(),split=integer(),id=character())
valid <- setdiff(genes,excluded$id)
stopifnot(length(valid)>.95*length(genes))
print(excluded)
write_precise(excluded,file.path(out,"position_spacing_ties.tsv"))
write_precise(rbindlist(sample_info),file.path(out,"position_spacing_inputs.tsv"))

# 29ps14.3  Change the control scale last ----
# Rank and rank_baseline use the same selected positions.
# They differ only in how the held control is balanced.
# Evaluate both a log and a rank difference outside selection.
checked_log <- v[,7:12]-v[,1:6]
checked_rank <- ranked[,7:12]-ranked[,1:6]
fields <- c("midpoint","GC","CG","hidden","unresolved","bp","first","last")
support <- positions <- list()
for (run in runs) {
  j <- run$index
  plan <- plans[[j]]
  z <- run$selected[id %in% valid]
  h <- z$h
  l <- z$l
  stopifnot(identical(z$id,valid),all(h!=l),all(d$id[h]==z$id & d$id[l]==z$id))
  check <- rowMeans(checked_log[,plan$checked])
  percentile <- rowMeans(checked_rank[,plan$checked])
  for (label in c(run$label,if (run$label=="rank") "rank_baseline")) {
    baseline <- if (label=="rank_baseline") ranked else v
    matrix <- features(d,fields,rowMeans(baseline[,plan$control]))
    fit <- orientation_summary(d,list(h=h,l=l),matrix)
    mass <- fit$weights[h,1L]
    if (length(valid)==length(genes) && label %in% c("usual","rank_baseline")) {
      before <- prior[method==run$label & split==j-1L]
      stopifnot(max(abs(mass-before$weight))<1e-8)
    }
    support[[length(support)+1L]] <- cbind(rule=label,split=j-1L,
          verified_signal=sum(mass*(check[h]-check[l])),
          verified_percentile=sum(mass*(percentile[h]-percentile[l])),fit$info)
    positions[[length(positions)+1L]] <- data.table(id=z$id,high=d$block[h],low=d$block[l],
                                                   weight=mass,split=j-1L,rule=label)
  }
}
fits <- rbindlist(support)
selected <- rbindlist(positions)
print(fits[,.(n=unique(n),held_log=mean(verified_signal),held_percentile=mean(verified_percentile)),by=rule])
write_precise(fits,file.path(out,"position_spacing_support.tsv"))
write_precise(selected,file.path(out,"position_spacing_pairs.tsv.gz"))
saveRDS(selected,file.path(out,"spacing_pairs.rds"))
cat("Saved",length(valid),"common genes in",out,"\n")
