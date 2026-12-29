# 62_mixture_critique/section_62c_support.R
# Can any two mixtures of the measured mature profiles explain the held-out B-minus-A contrast?
# Unit    An available CpG, then one equally weighted supported window.
# Inputs  62a laboratory samples, group membership and dyad calls, 62b adult atlas counts.
# Outputs 62_mixture_critique/tables/{selected,profiles,pools,fold_bounds,allowed_variation}.tsv.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62c_support.R

source("62_mixture_critique/dna_inputs.R")
windows <- readRDS(file.path(out,"windows.rds"))
libraries <- read.delim(file.path(out,"libraries.tsv"))
dyads <- readRDS(file.path(out,"dyads.rds"))
atlas <- readRDS(file.path(out,"atlas.rds"))
laboratory <- measured_percent(dyads$modified,dyads$depth)
mature <- measured_percent(atlas$modified,atlas$depth)
supports <- list(all_lab=character(),shared7=seven,shared12=twelve)

# 1. A measurement is useful for transport only when every included
# population covers that exact dyad. A missing class call is not zero.
available <- rowSums(is.finite(mature[,seven]))==length(seven)
i <- which(windows$gain11 & windows$arm=="A")[1]
rows <- which(dyads$index==i)
print(data.frame(chrom=windows$chrom[i],start=windows$start[i],pos=dyads$pos[rows],
                 shared7=available[rows],mature[rows,seven]))
cat(sum(available),"of",length(available),"dyads shared by seven classes\n")

# 2. Count calls supporting each included profile. Measure the opposite
# control suffix and mutant match separately by sex in each age comparison.
support <- reference <- observed <- list()
for (label in names(supports)) {
  classes <- supports[[label]]
  values <- cbind(laboratory,dyads$depth,mature[,classes,drop=FALSE])
  usable <- rowSums(!is.finite(values))==0L
  grid <- window_means(dyads$index,values,usable)
  for (code in screens) for (group in c("A","B")) {
    tag <- data.frame(spec=label,screen=code,arm=group)
    eligible <- windows$arm==group & windows[[paste0("gain",code)]]
    use <- eligible & grid$n>0
    support[[length(support)+1L]] <- data.frame(tag,windows=sum(use),n_dyads=sum(grid$n[use]),
      possible_windows=sum(eligible),possible_dyads=sum(windows$n[eligible]))
    # The original downstream linear programs receive a twelve-digit
    # text export. Match binary64 summation in genomic order first.
    chosen <- grid$means[use,]
    np <- reticulate::import("numpy",convert=FALSE)
    means <- setNames(array_from_file(np$mean(np$ascontiguousarray(chosen),axis=0L)),colnames(chosen))
    stopifnot(max(abs(means-colMeans(chosen)))<1e-10)
    for (cell in classes) {
      n <- atlas$depth[usable & use[dyads$index],cell]
      stopifnot(min(n)>0L)
      reference[[length(reference)+1L]] <- data.frame(tag,cell=cell,mean=means[cell],calls=sum(n),
                                                     one=sum(n==1),two=sum(n==2),row.names=NULL)
    }
    for (age in c("P12","adult")) {
      ctrl <- screen_pools(libraries,code,age,"control")
      mut <- screen_pools(libraries,code,age,"mutant")
      observed[[length(observed)+1L]] <- data.frame(tag,age=age,rep=libraries$rep[ctrl],
        sex=sexes,control_pool=libraries$sample_id[ctrl],mutant_pool=libraries$sample_id[mut],
        ctrl=means[ctrl],mut=means[mut],change=means[mut]-means[ctrl],
        depth_ctrl=means[16L+ctrl],depth_mut=means[16L+mut],row.names=NULL)
    }
  }
}
support <- do.call(rbind,support)
reference <- do.call(rbind,reference)
observed <- do.call(rbind,observed)
print(subset(support,screen=="11"))
write_precise(support,file.path(out,"selected.tsv"))
write_precise(reference,file.path(out,"profiles.tsv"))
write_precise(observed,file.path(out,"pools.tsv"))
# Downstream optimization used twelve significant digits from the text file.
write_precise(reference,file.path(out,"profiles_model.tsv"),digits=12L)
write_precise(observed,file.path(out,"pools_model.tsv"),digits=12L)

# 3. For each held-out sex and batch, calculate mutant minus control in B
# less the same difference in A. Every mixture's A − B value lies between
# the smallest and largest class values. Their range is the maximum change.
keys <- c("spec","screen","sex","age","rep")
left <- subset(observed,arm=="A")
right <- subset(observed,arm=="B")
stopifnot(!anyDuplicated(left[keys]),identical(unname(as.matrix(left[keys])),unname(as.matrix(right[keys]))))
folds <- data.frame(left[keys],ctrl_A=left$ctrl,ctrl_B=right$ctrl,mut_A=left$mut,mut_B=right$mut,
  delta_A=left$change,delta_B=right$change,B_minus_A=right$change-left$change,
  depth_ratio=(left$depth_mut/left$depth_ctrl)/(right$depth_mut/right$depth_ctrl),
  span=NA_real_,high=NA_character_,low=NA_character_,gap=NA_real_)
folds <- folds[do.call(order,c(folds[keys],method="radix")),]
span_rows <- list()
for (label in c("shared7","shared12")) {
  values <- sapply(screens,function(code) {
    d <- reference[reference$spec==label & reference$screen==code,]
    high <- setNames(d$mean[d$arm=="A"],d$cell[d$arm=="A"])
    low <- setNames(d$mean[d$arm=="B"],d$cell[d$arm=="B"])
    stopifnot(identical(names(high),names(low)))
    delta <- high-low
    delta[order(names(delta),method="radix")]
  })
  for (code in screens) {
    delta <- values[,code]
    i <- folds$spec==label & folds$screen==code
    folds$span[i] <- diff(range(delta))
    folds$high[i] <- names(which.max(delta))
    folds$low[i] <- names(which.min(delta))
    folds$gap[i] <- folds$B_minus_A[i]-folds$span[i]
  }
  # Allowing different mixtures in every assignment can only widen the
  # average range. These overlapping screens are not independent replicates.
  adults <- folds[folds$age=="adult" & folds$spec==label,]
  span_rows[[label]] <- data.frame(spec=label,observed=mean(adults$B_minus_A),
    avg_span=diff(range(rowMeans(values))),span_avg=mean(adults$span),
    min_gap=min(adults$gap),avg_gap=mean(adults$gap))
}
limits <- do.call(rbind,span_rows)
stopifnot(all(limits$span_avg>=limits$avg_span-1e-8))
print(limits)
print(aggregate(cbind(delta_A,delta_B,B_minus_A,depth_ratio)~spec+rep+sex,subset(folds,age=="adult"),mean))
write_precise(folds,file.path(out,"fold_bounds.tsv"))
write_precise(limits,file.path(out,"allowed_variation.tsv"))
cat("Saved all held-out pools, class profiles and mixture ranges to",out,"\n")
