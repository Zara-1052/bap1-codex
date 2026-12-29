# 46_ring_dna/section_46ac_mature_mixtures.R
# Can exchanging adult cell-class proportions alone reproduce the joint-gain DNA response?
# Unit: summit group on identical dyads in reference cells and all eight adult lab pools.
# Inputs: 46k/p summit labels and activity, 60d–f cell counts and adult grid.
# Outputs: 46_ring_dna/tables/mature_{cores.rds,effects.tsv.gz,mixture_bounds.tsv,
# eligibility.tsv,grid.tsv}. Working directory: research/R
# Rscript 46_ring_dna/section_46ac_mature_mixtures.R

suppressPackageStartupMessages(library(dplyr))
source("60_composition/library_grid.R")
source("60_composition/panel_weights.R")
source("46_ring_dna/quartet_contrasts.R")
source("shared/precision.R")
tables <- "46_ring_dna/tables"
sites <- readRDS(file.path(tables,"properties.rds"))
normal <- data.table::fread(file.path(tables,"normal_features.tsv.gz"),na.strings="NA",data.table=FALSE)
pools <- dna_pools()[9:16, ]
data.table::setDTthreads(1L)
support_sets <- list(GC="Granule",GC5="Granule",regions=granule_regions,
                    classes=granule_groups,six=cell_types[1:6],all12=cell_types)
stopifnot(all(sites$center==normal$center))
sites[c("P20","P21")] <- normal[c("P20","P21")]
x <- filter(sites,ring_direction %in% c("gain","other"),ub_direction=="gain")
print(count(x,panel,ring_direction,ctrl_ac))

# 1. Locate dyads using the 60d common grid before requiring available
# lab counts. Overlapping summits keep independent rows in the same matrix.
grid <- load_grid()
positions <- focal_positions(grid,x)
used <- sort.int(unique(c(positions$core$slot,positions$flank$slot)))
for (zone in names(positions)) positions[[zone]]$slot <- match(positions[[zone]]$slot,used)
lab <- vapply(1:8,function(i) read_lab("mod",i)[used],numeric(length(used)))
colnames(lab) <- pools$sample_id
reference <- audit <- list()
for (name in categories) {
  a <- get_counts(name)[used, ,drop=FALSE]
  stopifnot(all(a[,1]<=a[,2]))
  reference[[name]] <- a
  audit[[name]] <- data.frame(category=name,dyads=nrow(a),covered=sum(a[,2]>0),reads=sum(a[,2]))
}
print(bind_rows(audit))
write_precise(bind_rows(audit),file.path(tables,"mature_grid.tsv"))
for (parts in list(granule_regions,granule_groups))
  stopifnot(all(Reduce("+",reference[parts])==reference$Granule))

# 2. First require a common set across every included cell type. Within
# each summit give these dyads equal weight. Empty summits remain missing.
summit_profiles <- function(region,markers,threshold) {
  keep <- complete.cases(lab)
  for (marker in markers) keep <- keep & reference[[marker]][,2]>=threshold
  counts <- restrict_positions(positions[[region]],keep)
  average <- Matrix::sparseMatrix(i=counts$locus,j=counts$slot,
          x=1/counts$n[counts$locus],dims=c(nrow(x),length(used)))
  stopifnot(max(abs(Matrix::rowSums(average)-(counts$n>0)))<1e-9)
  external <- vapply(markers,function(name) {
    v <- reference[[name]]
    y <- numeric(length(used))
    y[keep] <- 100*v[keep,1]/v[keep,2]
    y
  },numeric(length(used)))
  values <- cbind(lab,external)
  values[!keep, ] <- 0
  observed <- as.matrix(average%*%values)
  observed[counts$n==0, ] <- NA_real_
  list(scores=observed,n=counts$n)
}
reference_groups <- function(panel,label) {
  within <- x$panel==panel
  gains <- within & x$ring_direction=="gain"
  below <- within & x$ring_direction=="other"
  active <- if (label=="control_ac") x$ctrl_ac else
       x[[label]]>quantile(x[[label]][gains],.8,names=FALSE)
  list(gains & active,gains & !active,below & active,below & !active)
}

# 3. Each biological contrast uses one row per tissue pool. A common
# difference in two mixtures must satisfy all requested group changes.
design <- with(pools,cbind(intercept=1,mutant=as.integer(condition=="mutant"),
                    male=as.integer(sex=="male"),batch2=as.integer(batch==2)))
inverse <- solve(crossprod(design))
adult_contrast <- function(y) {
  beta <- inverse%*%t(design)%*%y
  error <- sqrt(inverse[2,2]*colSums((y-design%*%beta)^2)/4)
  half <- qt(.975,4)*error
  data.frame(delta=beta[2, ],lo=beta[2, ]-half,hi=beta[2, ]+half,row.names=NULL)
}

# For n profiles write the mixture shift as n increases minus n
# decreases. Their sums must agree and cannot exceed one. Minimize
# the exchanged fraction, with the remaining shared mass unconstrained.
minimum_exchange <- function(reference,lower,upper) {
  optimizer <- reticulate::import("scipy.optimize",convert=FALSE)
  n <- ncol(reference)
  cost <- c(rep(1,n),rep(0,n))
  sum_zero <- matrix(c(rep(1,n),rep(-1,n)),1)
  effect <- cbind(reference,-reference)
  restrictions <- rbind(effect,-effect,cost)
  limits <- c(upper,-lower,1)
  fit <- optimizer$linprog(cost,A_ub=restrictions,b_ub=limits,A_eq=sum_zero,b_eq=list(0),
             bounds=reticulate::tuple(0,NULL),method="highs",options=reticulate::dict(presolve=TRUE,threads=1L))
  if (reticulate::py_to_r(fit$status)==2L) return(data.frame(feasible=FALSE,minimum=NA_real_))
  if (!reticulate::py_to_r(fit$success)) stop(reticulate::py_to_r(fit$message))
  value <- array_from_file(fit$x)
  change <- value[1:n]-value[n+1:n]
  predicted <- as.vector(reference%*%change)
  stopifnot(abs(sum(change))<1e-7,all(predicted>=lower-1e-5 & predicted<=upper+1e-5))
  data.frame(feasible=TRUE,minimum=sum(value[1:n]),as.list(setNames(change,colnames(reference))))
}

# 4. Test both the exact estimates and their library intervals. A
# failed point match may become feasible when uncertainty is included.
assess <- function(frame,tag) {
  results <- list()
  for (test in c("dual","both_panels")) {
    rows <- if (test=="dual") 1:2 else 1:4
    estimate <- adult_contrast(t(frame[rows,1:8]))
    profile <- frame[rows,-(1:8),drop=FALSE]
    point <- minimum_exchange(profile,estimate$delta,estimate$delta)
    interval <- minimum_exchange(profile,estimate$lo,estimate$hi)
    results[[test]] <- bind_rows(data.frame(tag,test,rule="means",point),
                                 data.frame(tag,test,rule="intervals",interval))
  }
  bind_rows(results)
}
cores <- bounds <- stats <- eligibility <- list()
for (case in names(support_sets)) for (zone in c("core","flank")) {
  markers <- support_sets[[case]]
  obs <- summit_profiles(zone,markers,if (case=="GC5") 5 else 1)
  if (zone=="core")
    cores[[case]] <- data.frame(x[c("chrom","center","panel","row","ctrl_ac","ring_direction")],
                             support=case,n=obs$n,obs$scores,check.names=FALSE)
  for (panel in c("ring","ub")) for (active in c("control_ac","P20","P21")) {
    sets <- reference_groups(panel,active)
    chosen <- lapply(sets,function(g) which(g & obs$n>0))
    tag <- data.frame(panel,active,window=zone,support=case,
                      setNames(as.list(lengths(chosen)),paste0("n",1:4)))
    eligibility[[length(eligibility)+1L]] <- transform(tag,included=min(lengths(chosen))>=5)
    if (min(lengths(chosen))<5) next
    means <- do.call(rbind,lapply(chosen,function(i) colMeans(obs$scores[i,,drop=FALSE])))
    contrast <- quartet_matrix%*%means
    fit <- adult_contrast(t(contrast[,1:8]))
    stats[[length(stats)+1L]] <- data.frame(tag,group=rownames(contrast),
              control=rowMeans(contrast[,1:4]),mutant=rowMeans(contrast[,5:8]),fit,contrast,
              check.names=FALSE,row.names=NULL)
    if (length(markers)>1L) bounds[[length(bounds)+1L]] <- assess(means,tag)
  }
  cat(case,zone,sum(obs$n>0),"supported sites\n")
}
models <- bind_rows(bounds)
print(count(models,support,test,rule,feasible))
saveRDS(bind_rows(cores),file.path(tables,"mature_cores.rds"))
write_precise(bind_rows(stats),file.path(tables,"mature_effects.tsv.gz"))
write_precise(models,file.path(tables,"mature_mixture_bounds.tsv"))
write_precise(bind_rows(eligibility),file.path(tables,"mature_eligibility.tsv"))
cat("Saved mixture results and exclusions in",tables,"\n")
