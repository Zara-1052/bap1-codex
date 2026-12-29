# 58_evoc/section_58n_local_timing.R
# Can a different amount of maturation and gap contraction at every CpG explain T and H together?
# Unit: the T mean, T gap and H gap at one measured dyad, in points cubed for the determinant.
# Inputs: 58g aligned assays, 56a selections and 53d sequence preferences.
# Outputs: tables/timing_site.tsv, timing_site_support.tsv and timing_omissions.rds.
# Working directory: research/R
# Rscript 58_evoc/section_58n_local_timing.R

suppressPackageStartupMessages(library(dplyr))
source("58_evoc/paired_assays.R")
source("58_evoc/timing_residual.R")
data <- paired_strands()
jobs <- chemical_assignments()
directions <- side_definitions(data$design)
common_em <- apply(data$em_depth,c(1),min)>=1
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
data.table::setDTthreads(1L)

# 1. All-site comparisons use the two physical strands without
# choosing a favored strand. Restrict both EM and evoC to complete
# measurements. Use only early control, adult control and adult mutant.
one <- jobs[["11F"]]
use <- screen_sites(data$panel,one$screen)$gain & data$common>=2 & common_em
id <- one$test[c(1,3,4)]
example <- timing_residual(data$value[use,id,,,drop=FALSE]/100,data$depth[use,id,,drop=FALSE],"corrected")
print(head(cbind(data$panel[use,1:3],example)))
print(colMeans(example))

# 2. Vary minimum depth and sequence subset. The other-assay check
# uses EM total protection as the third mean but retains both evoC
# gaps on this same pool. Neither assay supplies new animals.
fit_timing <- function(job) {
  sets <- screen_sites(data$panel,job$screen)
  pools <- job$test[c(1,3,4)]
  observed <- fits <- list()
  for (group in evoc_groups) {
    methods <- if (group=="gain") c("all","strong","aligned","opposed") else c("all","strong")
    for (method in methods) for (minimum in 1:3) {
      include <- which(sets[[group]] & directions[[method]]$keep & data$common>=minimum & common_em)
      stopifnot(length(include)>100L)
      v <- data$value[include,pools,,,drop=FALSE]/100
      n <- data$depth[include,pools,,drop=FALSE]
      second <- rowMeans(data$em[include,pools[3]-8L,])/100
      chrom <- data$chrom[include]
      size <- omit_sums(chrom,rep(1,length(include)))[,1]
      modes <- if (minimum==1L) c("raw","other") else c("raw","other","corrected")
      for (mode in modes) {
        values <- timing_residual(v,n,mode,second)
        estimated <- omit_sums(chrom,values)/size
        key <- data.frame(group,method,depth=minimum,mode)
        tag <- paste(group,method,minimum,mode)
        fits[[tag]] <- list(key=key,value=estimated)
        observed[[tag]] <- data.frame(key,sex=job$sex,screen=as.integer(job$screen),n=length(include),
                                      as.list(estimated[1,]))
      }
    }
  }
  cat(job$screen,job$sex,length(fits),"timing comparisons\n")
  list(fits=fits,values=bind_rows(observed))
}
result <- parallel::mclapply(jobs,fit_timing,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(result,is.list,TRUE))
if (length(bad)) stop(result[[bad[1]]])
by_job <- lapply(result,"[[","fits")
stopifnot(all(vapply(by_job,function(x) identical(names(x),names(by_job[[1]])),TRUE)))
support <- bind_rows(lapply(result,"[[","values"))

# 3. Average first within the same adult pair for its reported
# value. The uncertainty interval instead omits shared chromosomes.
pairs <- vapply(jobs,function(job) paste0(job$sex,3L-job$adult),"")
estimates <- bind_rows(lapply(names(by_job[[1]]),function(key) {
  values <- lapply(by_job,function(x) x[[key]]$value)
  estimated <- Reduce("+",values)/length(values)
  omit <- estimated[-1,"delta"]
  half <- qt(.975,18)*sqrt(18/19*sum((omit-mean(omit))^2))
  delta <- estimated[1,"delta"]
  pools <- tapply(vapply(values,function(x) x[1,"delta"],0),pairs,mean)
  data.frame(by_job[[1]][[key]]$key,as.list(estimated[1,]),lo=delta-half,hi=delta+half,as.list(pools),row.names=NULL)
}))
print(filter(estimates,group=="gain",method=="all",depth==2))
saveRDS(by_job,file.path(evoc_tables,"timing_omissions.rds"))
write_precise(support,file.path(evoc_tables,"timing_site_support.tsv"))
write_precise(estimates,file.path(evoc_tables,"timing_site.tsv"))
cat(nrow(estimates),"timing fits in",evoc_tables,"\n")
