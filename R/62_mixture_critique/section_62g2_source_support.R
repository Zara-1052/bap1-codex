# 62_mixture_critique/section_62g2_source_support.R
# How sensitive is the mature reference bound to missing sites and regional composition?
# Unit    A dyad and window shared by the included source populations under each coverage rule.
# Inputs  62g preparation, granule cluster and laboratory dyad counts.
# Outputs 62_mixture_critique/tables/coverage_profiles.tsv.gz, coverage_limits.tsv.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62g2_source_support.R

source("62_mixture_critique/dna_inputs.R")
data <- readRDS(file.path(out,"coverage_groups.rds"))
cells <- read.delim(file.path(out,"nuclei.tsv"))
q <- data$q
lab <- do.call(cbind,data$lab)
total <- Reduce("+",data$samples)
regions <- sort(unique(cells$region),method="radix")

# 1. A region can have multiple source preparations. Removing a source
# can change both the class mean and which CpGs remain measured.
by_region <- setNames(lapply(regions,function(name) {
  samples <- unique(cells$sample[cells$region==name])
  Reduce("+",data$samples[samples])
}),regions)
stopifnot(all(Reduce("+",by_region)==total))
regional_granule <- array(0L,c(nrow(total),length(regions),2L),dimnames=list(NULL,regions,NULL))
for (region in regions) regional_granule[,region,] <- by_region[[region]][,"Granule",]
split_granule <- function(alternative) {
  names <- c(paste0("G_",dimnames(alternative)[[2]]),twelve[-1L])
  values <- array(0L,c(nrow(total),length(names),2L),dimnames=list(NULL,names,NULL))
  values[,seq_len(ncol(alternative)),] <- alternative
  values[,twelve[-1L],] <- total[,twelve[-1L],]
  values
}
scenarios <- rbind(data.frame(case=c("all","split","split"),label=c("none","region","cluster")),
                   data.frame(case="omit_sample",label=names(data$samples)),
                   data.frame(case="omit_region",label=regions))
print(scenarios)

# 2. A missing reference fraction is allowed to range from 0 to 100%.
# Maintain the same set of dyads for both extremes and for the lab response.
np <- reticulate::import("numpy",convert=FALSE)
profiles <- limits <- list()
for (k in seq_len(nrow(scenarios))) {
  trial <- scenarios[k,]
  source <- switch(trial$case,all=total,
    split=split_granule(if (trial$label=="region") regional_granule else data$clusters),
    omit_sample=total-data$samples[[trial$label]],omit_region=total-by_region[[trial$label]])
  stopifnot(all(colSums(source[,,2])>0))
  for (classes in c(7L,12L)) {
    size <- ncol(source)-(12L-classes)
    first <- seq_len(size)
    levels <- dimnames(source)[[2]][first]
    ref <- measured_percent(source[,first,1],source[,first,2])
    missing <- !is.finite(ref)
    low <- high <- ref
    low[missing] <- 0
    high[missing] <- 100
    matrix <- cbind(low,high,lab)
    thresholds <- if (trial$case=="all") c(complete=0,allow_one=1,all=size) else c(complete=0)
    for (rule in names(thresholds)) {
      keep <- rowSums(missing)<=thresholds[rule]
      window <- window_means(data$index,matrix,keep)
      for (s in seq_along(screens)) {
        code <- screens[s]
        tag <- data.frame(trial,classes=classes,rule=rule,screen=code,row.names=NULL)
        bound <- list()
        for (group in c("A","B")) {
          use <- q$arm==group & q[[paste0("gain",code)]] & window$n>0
          if (!any(use)) stop("No support for ",trial$label," ",code," ",group)
          # Keep the same double-precision reduction before the rounded export.
          chosen <- window$means[use,,drop=FALSE]
          values <- array_from_file(np$mean(np$ascontiguousarray(chosen),axis=0L))
          stopifnot(max(abs(values-colMeans(chosen)))<1e-10)
          lower <- unname(values[first])
          upper <- unname(values[first+size])
          control <- values[2*size+2*s-1L]
          mutant <- values[2*size+2*s]
          profiles[[length(profiles)+1L]] <- data.frame(tag,arm=group,cell=levels,lower=lower,upper=upper,
            weight_missing=(upper-lower)/100,ctrl=control,mut=mutant,row.names=NULL)
          bound[[group]] <- list(low=lower,high=upper,delta=mutant-control,n=sum(use),cg=sum(window$n[use]))
        }
        # At a fixed CpG a class cannot take different missing values by
        # genotype. Force the same-class diagonal to zero before maximizing.
        a <- bound$A
        b <- bound$B
        possible <- outer(a$high-b$low,a$low-b$high,"-")
        diag(possible) <- 0
        best <- which.max(t(possible))-1L
        observed <- b$delta-a$delta
        limits[[length(limits)+1L]] <- data.frame(tag,n_A=a$n,n_B=b$n,cg_A=a$cg,cg_B=b$cg,
          observed=observed,range=max(possible),gap=observed-max(possible),
          control_type=levels[best%/%size+1L],mutant_type=levels[best%%size+1L],row.names=NULL)
      }
    }
  }
  cat(trial$case,trial$label,"completed\n")
}
limits <- do.call(rbind,limits)
profiles <- do.call(rbind,profiles)
print(aggregate(cbind(gap,n_A,n_B)~case+classes+rule,limits,min))
write_precise(profiles,file.path(out,"coverage_profiles.tsv.gz"))
write_precise(profiles,file.path(out,"coverage_profiles_model.tsv.gz"),digits=12L)
write_precise(limits,file.path(out,"coverage_limits.tsv"))
cat(nrow(limits),"source and support variants saved to",out,"\n")
