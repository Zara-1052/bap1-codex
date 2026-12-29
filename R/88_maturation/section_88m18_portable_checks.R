# 88_maturation/section_88m18_portable_checks.R
# Can the developmental limits and figure be recovered on a laptop?
# Unit: one window, displayed sample, assignment or bootstrap chromosome count.
# Inputs: the 88m05–16 saved tables named below. Base R only.
# Outputs: console checks and three genomic intervals. No new files required.
# Working directory: research/R
# Rscript 88_maturation/section_88m18_portable_checks.R

folder <- "88_maturation/tables"
tab <- function(name) read.delim(file.path(folder,name),check.names=FALSE)
object <- function(name) readRDS(file.path(folder,paste0(name,".rds")))
windows <- object("figure_windows")
weights <- object("figure_weights")
draws <- object("chromosome_draws")
ids <- tab("figure_ids.tsv")
levels <- tab("extended_levels.tsv")
fig <- tab("figure_values.tsv")
points <- tab("figure_samples.tsv")
changes <- tab("extended_changes.tsv")
bounds <- tab("extended_bounds.tsv")
totals <- tab("extended_sums.tsv.gz")
external <- c("P7","P21","Granule","weeks7a","weeks7b","weeks79a","weeks79b")
normal <- c(external,"P12_C","adult_C")
lab <- c("P12_C","P12_M","adult_C","adult_M")
metrics <- c("KR","Ac","core","outer","D")
agree <- function(value,reference) {
  if (length(value)!=length(reference) || anyNA(c(value,reference)) ||
      max(abs(value-reference))>1e-7) {
    print(head(data.frame(value,reference)))
    stop("Expected agreement to 1e-7 percentage point")
  }
}

# 1. Match the per-window value of each held DNA pool or external
# measurement with its applied weight. A window can have different
# roles in other assignments. No weight should be lost here.
stopifnot(!anyDuplicated(weights[c("row","assignment")]),!anyDuplicated(windows[c("row","band")]))
error <- numeric(nrow(levels))
for (i in seq_len(nrow(levels))) {
  row <- levels[i,]
  s <- weights[weights$assignment==row$assignment & weights$arm==row$arm,]
  p <- windows[windows$band==row$band,]
  data <- p[match(s$row,p$row),]
  stopifnot(all(data$row==s$row),nrow(data)==row$n,abs(sum(s$applied)-1)<1e-8)
  fields <- c(as.character(ids[ids$assignment==row$assignment,lab]),external)
  calculated <- colSums(data[fields]*s$applied)
  expected <- as.numeric(row[c(lab,external)])
  agree(calculated,expected)
  error[i] <- max(abs(calculated-expected))
}
cat(nrow(levels)*length(fields),"window-based estimates, largest difference",max(error),"points\n")

# 2. Return to sample names. He contributes two animals per age.
# Every test pool in the lab contributes in two rotations.
core <- levels[levels$band=="core",]
outer <- levels[levels$band=="outer",]
value <- function(d,g,name) {
  ix <- which(d$arm==g)
  d[[name]][ix][match(ids$assignment,d$assignment[ix])]
}
normal_gap <- list()
for (name in c(external,lab)) {
  profile <- if (startsWith(name,"weeks")) sub("[ab]$","",name) else name
  k <- value(core,"KR",name)
  a <- value(core,"Ac",name)
  regional <- value(outer,"Ac",name)-value(outer,"KR",name)
  normal_gap[[name]] <- a-k-regional
  comparison <- cbind(KR=k,Ac=a,core=a-k,outer=regional,D=a-k-regional)
  index <- if (startsWith(name,"P12")) 2L else 3L
  pool <- if (name %in% lab) paste0(substr(ids$assignment,4,4),
                   3L-as.integer(substr(ids$assignment,index,index))) else rep(name,nrow(ids))
  for (sample in unique(pool)) {
    matched <- points[points$profile==profile & points$pool==sample,metrics]
    agree(colMeans(comparison[pool==sample,,drop=FALSE]),as.numeric(matched))
  }
}
for (i in seq_len(nrow(fig))) {
  row <- fig[i,]
  agree(mean(points[[row$metric]][points$profile==row$profile]),row$mean)
}
for (name in metrics) {
  point <- function(label) fig$mean[fig$profile==label & fig$metric==name]
  early <- point("P12_M")-point("P12_C")
  adult <- point("adult_M")-point("adult_C")
  for (term in c("early","adult","interaction"))
    agree(switch(term,early=early,adult=adult,interaction=adult-early),
          changes$mean[changes$metric==name & changes$term==term])
}
contrast <- normal_gap$adult_M-normal_gap$adult_C
span <- apply(as.data.frame(normal_gap[normal]),1,function(v) diff(range(v)))
estimate <- c(adult_effect=mean(contrast),maximum_exchange=mean(span),excess=mean(contrast)-mean(span))
agree(estimate,bounds$mean[match(names(estimate),bounds$profile)])
print(estimate)

# 3. Use the saved chromosome multiplicities, without fitting
# or loading any weight model, to reconstruct each genomic interval.
# Re-evaluate all possible extrema inside each assignment.
bootstrap <- draws[-1,,drop=FALSE]
score <- lapply(ids$assignment,function(sc) {
  fields <- c(normal,"adult_M")
  z <- matrix(0,nrow(bootstrap),length(fields),dimnames=list(NULL,fields))
  for (group in c("KR","Ac")) for (zone in c("core","outer")) {
    x <- totals[totals$assignment==sc & totals$arm==group & totals$band==zone,]
    x <- x[order(x$chrom),]
    stopifnot(all(x$chrom==1:19))
    weight <- as.vector(bootstrap%*%x$weight)
    stopifnot(min(weight)>0)
    sign <- if ((group=="Ac")==(zone=="core")) 1 else -1
    z <- z+sign*(bootstrap%*%as.matrix(x[fields]))/weight
  }
  observed <- z[,"adult_M"]-z[,"adult_C"]
  allowed <- apply(z[,normal],1,function(v) diff(range(v)))
  cbind(adult_effect=observed,maximum_exchange=allowed,excess=observed-allowed)
})
average <- Reduce(`+`,score)/length(score)
intervals <- apply(average,2,quantile,c(.025,.975))
print(intervals)
for (name in colnames(intervals))
  agree(intervals[,name],as.numeric(bounds[bounds$profile==name,c("lo","hi")]))

# 4. The broader comparisons use absolute effects. The weighted
# extent is averaged across assignments before testing the excess.
for (code in c("cg","cac")) {
  assignment <- tab(paste0(code,"_assignments.tsv.gz"))
  results <- tab(paste0(code,"_bounds.tsv"))
  key <- c("support","panel","ref","arm","band")
  labels <- function(x) do.call(paste,c(x[key],list(sep="|")))
  id <- labels(assignment)
  stopifnot(all(table(id)==8L))
  obs <- tapply(assignment$observed,id,mean)
  width <- tapply(assignment$span,id,mean)
  estimates <- cbind(observed=obs,span=width,excess=abs(obs)-width)
  j <- cbind(match(labels(results),rownames(estimates)),match(results$metric,colnames(estimates)))
  agree(estimates[j],results$mean)
  cat(code,nrow(results),"assignment checks\n")
}

# 5. Check the five original sign summaries and all remaining
# conditional columns from the same eight-rotation means.
assigned <- tab("conditional_assignments.tsv")
summary <- tab("conditional.tsv")
label <- function(x) paste(x$bands,x$threshold,x$selection,x$arm)
stopifnot(all(table(label(assigned))==8L))
for (term in unique(summary$column)) {
  x <- summary[summary$column==term,]
  means <- tapply(assigned[[term]],label(assigned),mean)
  agree(means[label(x)],x$mean)
}
cat(nrow(summary),"conditional estimates and all portable checks passed\n")
