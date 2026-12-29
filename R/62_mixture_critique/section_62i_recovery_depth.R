# 62_mixture_critique/section_62i_recovery_depth.R
# Could selective recovery of modified molecules alone account for the panel difference?
# Unit    Per-CpG count within a window, summarized by held-out pool and arm.
# Inputs  45a ordinary tiles, 62a reconstructed calls and library key, 62c pools, 62d rankings.
# Outputs 62_mixture_critique/tables/global_depth.tsv, threshold.tsv, depth_by_pool.tsv, depth_contrasts.tsv.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62i_recovery_depth.R

source("62_mixture_critique/dna_inputs.R")
q <- readRDS(file.path(out,"windows.rds"))
libraries <- read.delim(file.path(out,"libraries.tsv"))
dyads <- readRDS(file.path(out,"dyads.rds"))
ranked <- read.delim(file.path(out,"ranks.tsv.gz"))
prior <- read.delim(file.path(out,"pools.tsv"))
selected <- q$arm %in% c("A","B") & rowSums(q[paste0("gain",screens)])>0
depth_fields <- paste0("cov",0:15)
nearby <- list(near=1:3,far=4:10)

# 1. Compare the direct dyad numerators to the 45a compact estimates
# under both weighting conventions. Check the control boundary before
# restricting to the two selected arms.
numerator <- rowsum(dyads$modified,dyads$index,reorder=FALSE)
denominator <- rowsum(dyads$depth,dyads$index,reorder=FALSE)
per_site <- rowsum(measured_percent(dyads$modified,dyads$depth),dyads$index,reorder=FALSE)/q$n
pooled <- 100*numerator/denominator
all_depth <- numeric(16L)
all_cg <- 0
tiles <- boundary <- tests <- list()
for (number in 1:19) {
  chr <- autosomes[number]
  x <- readRDS(file.path("45_acquisition/tiles",paste0(chr,".rds")))
  clean <- x$n>=5L & x$clean
  n <- as.matrix(x[depth_fields])
  all_cg <- all_cg+sum(x$n[clean])
  all_depth <- all_depth+colSums(n[clean,])
  idx <- which(q$chrom==number)
  target <- match(q$start[idx],x$start)
  stopifnot(!anyNA(target),all(x$n[target]==q$n[idx]),all(x$wide[target]),
            all(n[target,]==denominator[idx,]))
  rounded <- as.matrix(x[target,paste0("total",0:15)])
  weighted <- as.matrix(x[target,paste0("pooled",0:15)])
  tests[[chr]] <- data.frame(chrom=chr,windows=length(idx),depth_cells=length(target)*16,
    max_site_error=max(abs(rounded-per_site[idx,])),max_pooled_error=max(abs(weighted-pooled[idx,])))
  stopifnot(tests[[chr]]$max_site_error<5e-6,tests[[chr]]$max_pooled_error<5e-6)
  for (code in screens) {
    early <- screen_pools(libraries,code,"P12","control",held=FALSE)
    adult <- screen_pools(libraries,code,"adult","control",held=FALSE)
    old <- rowMeans(rounded[,adult])-rowMeans(rounded[,early])
    exact <- rowMeans(per_site[idx,adult])-rowMeans(per_site[idx,early])
    stopifnot(all((old>=20)==q[[paste0("gain",code)]][idx]))
    changed <- which((old>=20)!=(exact>=20))
    if (length(changed)) boundary[[length(boundary)+1L]] <- data.frame(chrom=chr,start=q$start[idx[changed]],
      screen=code,arm=q$arm[idx[changed]],original=old[changed],double=exact[changed],
      used=old[changed]>=20,row.names=NULL)
  }

  # 2. Remove every selected tile from both flanking definitions. A
  # neighboring tile can still be used for multiple target centers.
  hits <- idx[selected[idx]]
  offsets <- target[selected[idx]]
  allowed <- x$clean
  allowed[offsets] <- FALSE
  depth <- n/x$n
  records <- q[hits,c("chrom","start","n")]
  records$deep <- x$n5[offsets]==records$n
  measurements <- list(center=depth[offsets,],fraction=per_site[hits,],molecules=numerator[hits,]/records$n)
  for (key in names(nearby)) {
    steps <- nearby[[key]]
    shifts <- 500L*c(steps,-steps)
    count <- integer(nrow(records))
    sums <- matrix(0,nrow(records),16L)
    for (shift in shifts) {
      index <- match(records$start+shift,x$start)
      included <- !is.na(index) & allowed[index]
      sums[included,] <- sums[included,]+depth[index[included],]
      count <- count+included
    }
    measurements[[key]] <- sums/ifelse(count>0L,count,NA_real_)
  }
  for (name in names(measurements)) records[paste0(name,0:15)] <- as.data.frame(measurements[[name]])
  tiles[[chr]] <- records
  cat(chr,length(hits),"target windows\n")
}
libraries$normalization <- all_depth/all_cg
depth <- do.call(rbind,tiles)
changes <- do.call(rbind,boundary)
print(changes,digits=15)
write_precise(changes,file.path(out,"threshold.tsv"))
write_precise(libraries,file.path(out,"global_depth.tsv"))
write_precise(do.call(rbind,tests),file.path(out,"depth_checks.tsv"))
saveRDS(depth,file.path(out,"depth_windows.rds"))

# 3. Restore ranking order and look separately at deep and nearly
# equal-depth windows. Each sex supplies a comparison within the held batch.
identity <- function(d) paste(d$chrom,d$start,sep="/")
loc <- match(identity(ranked),identity(depth))
stopifnot(!anyDuplicated(identity(depth)),!anyNA(loc))
ranked <- cbind(ranked,depth[loc,setdiff(names(depth),c("chrom","start"))])
pool_summary <- function(d,ctrl,mut,norm) {
  x <- mean(d[[paste0("fraction",ctrl)]])
  y <- mean(d[[paste0("fraction",mut)]])
  total <- colMeans(d[paste0("center",c(ctrl,mut))])
  modified <- colMeans(d[paste0("molecules",c(ctrl,mut))])
  unmodified <- total-modified
  result <- data.frame(n=nrow(d),ctrl=x,mut=y,delta=y-x,
    ratio_m=modified[2]/modified[1]/norm,ratio_u=unmodified[2]/unmodified[1]/norm,
    ctrl_m=modified[1],mut_m=modified[2],ctrl_u=unmodified[1],mut_u=unmodified[2],
    odds_shift=(y/(100-y))/(x/(100-x)),row.names=NULL)
  for (name in c("center","near","far")) {
    columns <- d[paste0(name,c(ctrl,mut))]
    use <- complete.cases(columns)
    values <- colMeans(columns[use,])
    result[[paste0(name,"_n")]] <- sum(use)
    result[[paste0(name,"_ratio")]] <- values[2]/values[1]/norm
  }
  result
}
records <- comparisons <- list()
for (code in screens) for (age in c("adult","P12")) {
  controls <- screen_pools(libraries,code,age,"control")
  mutants <- screen_pools(libraries,code,age,"mutant")
  for (sex in 1:2) for (pct in c(100,10)) {
    j <- controls[sex]
    k <- mutants[sex]
    norm <- libraries$normalization[k]/libraries$normalization[j]
    d <- ranked[ranked$screen==code & ranked$rank<=ceiling(pct*ranked$total/100),]
    ratios <- d[[paste0("center",k-1L)]]/d[[paste0("center",j-1L)]]/norm
    conditions <- list(all=rep(TRUE,nrow(d)),min5=d$deep,stable_depth=ratios>=.9 & ratios<=1.1)
    for (name in names(conditions)) {
      label <- data.frame(screen=code,age=age,batch=libraries$rep[j],sex=sexes[sex],pct=pct,group=name)
      arms <- list()
      for (arm in c("A","B")) {
        use <- conditions[[name]] & d$arm==arm
        fit <- pool_summary(d[use,],j-1L,k-1L,norm)
        if (pct==100 && name=="all") {
          old <- prior[prior$spec=="all_lab" & prior$screen==code & prior$age==age &
                         prior$arm==arm & prior$sex==sexes[sex],]
          stopifnot(nrow(old)==1L,max(abs(c(fit$ctrl,fit$mut,fit$ctrl_m+fit$ctrl_u,fit$mut_m+fit$mut_u)-
             as.numeric(old[c("ctrl","mut","depth_ctrl","depth_mut")])))<1e-7)
        }
        records[[length(records)+1L]] <- data.frame(label,arm=arm,fit)
        arms[[arm]] <- fit
      }

      # 4. Pure selective dropout preserves the same relative recovery
      # for unmodified A and modified B. Also construct an unconstrained
      # four-class recovery example by scaling to the largest observed ratio.
      a <- arms$A
      b <- arms$B
      observed <- c(a$ratio_m,a$ratio_u,b$ratio_m,b$ratio_u)
      retention <- observed/max(observed)
      comparisons[[length(comparisons)+1L]] <- data.frame(label,n_A=a$n,n_B=b$n,contrast=b$delta-a$delta,
        odds_fall_A=1/a$odds_shift,odds_rise_B=b$odds_shift,unaffected_ratio=a$ratio_u/b$ratio_m,
        size_factor=max(observed),A_m=retention[1],A_u=retention[2],B_m=retention[3],B_u=retention[4],
        center=a$center_ratio/b$center_ratio,near=a$near_ratio/b$near_ratio,far=a$far_ratio/b$far_ratio)
    }
  }
}
comparisons <- do.call(rbind,comparisons)
print(aggregate(cbind(contrast,center,near,far,unaffected_ratio)~age+pct+group,comparisons,mean))
write_precise(do.call(rbind,records),file.path(out,"depth_by_pool.tsv"))
write_precise(comparisons,file.path(out,"depth_contrasts.tsv"))
cat("Saved coverage and recovery checks to",out,"\n")
