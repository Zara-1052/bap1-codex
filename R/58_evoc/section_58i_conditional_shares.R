# 58_evoc/section_58i_conditional_shares.R
# Is the change in the 5hmCG gap explained by a change in total modification alone?
# Unit: one oriented dyad measured in four held-out pools on both strands.
# Inputs: 58c evoC panel, 57a EM identities, 53d scores, 56a screens and 01 donor bridge.
# Outputs: tables/partition{,_support,_slots}.tsv.gz and partition_omissions.rds.
# Working directory: research/R
# Rscript 58_evoc/section_58i_conditional_shares.R

suppressPackageStartupMessages(library(dplyr))
source("58_evoc/product_shares.R")
data <- paired_strands()
jobs <- chemical_assignments()
directions <- side_definitions(data$design)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
data.table::setDTthreads(1L)

# 1. Give both sides of a dyad the same weight. For the adult
# comparison multiply the two control and two mutant T fractions.
# A zero numerator remains zero even when that strand has no T.
job <- jobs[["11F"]]
set <- screen_sites(data$panel,"11")$gain
sites <- oriented_sites(set,directions$strong,data$common,1L,data$chrom,data$panel$start)
y <- prefer_side(data$value[sites$index,job$test,,,drop=FALSE],sites$reverse)/100
t <- y[,3:4,,"T"]
w <- t[,1,1]*t[,1,2]*t[,2,1]*t[,2,2]
control_H <- y[,3,1,"H"]*t[,1,2]*t[,2,1]*t[,2,2]
first <- share_changes(sites$chrom,y,"H_per_T",FALSE)
print(first$support)
print(head(data.frame(row=sites$index,control_H,weight=w)))
stopifnot(abs(first$values[1,3]-100*sum(control_H)/sum(w))<1e-9)

# 2. Under age-specific weights only compare genotypes within age.
# Using both ages permits a direct change over time. Keep support
# rows when the weakest omission has effective size below 30.
measure_shares <- function(job) {
  masks <- screen_sites(data$panel,job$screen)
  fits <- counts <- values <- list()
  for (group in evoc_groups) for (minimum in c(1,3)) {
    methods <- if (group %in% c("gain","loss","stable")) setdiff(names(directions),"all") else "strong"
    rule <- paste0("all",minimum)
    for (method in methods) {
      s <- oriented_sites(masks[[group]],directions[[method]],data$common,minimum,data$chrom,data$panel$start)
      if (s$support$fewest_after_omit<100) next
      y <- prefer_side(data$value[s$index,job$test,,,drop=FALSE],s$reverse)/100
      types <- if (minimum==1 && method=="strong") share_types else "H_per_T"
      for (chemical in c(types,"diagnostic")) {
        scopes <- if (chemical=="H_per_T" || (group=="gain" && chemical!="diagnostic")) c("age","both") else "age"
        for (weight in scopes) {
          key <- data.frame(group,rule,method,chemical,weight)
          meta <- data.frame(key,screen=as.integer(job$screen),sex=job$sex)
          result <- if (chemical=="diagnostic") share_residuals(s$chrom,y) else
                         share_changes(s$chrom,y,chemical,weight=="both")
          name <- paste(group,rule,method,chemical,weight)
          counts[[name]] <- data.frame(meta[rep(1,nrow(result$support)),],result$support,row.names=NULL)
          if (min(result$support$smallest_effective)<30) next
          fits[[name]] <- side_record(key,result$tags,result$values)
          values[[name]] <- data.frame(meta[rep(1,nrow(result$tags)),],result$tags,
                              estimate=unname(result$values[1,]),row.names=NULL)
        }
      }
    }
  }
  cat(job$screen,job$sex,length(fits),"of",length(counts),"product fits retained\n")
  list(fits=fits,support=bind_rows(counts),observed=bind_rows(values))
}
result <- parallel::mclapply(jobs,measure_shares,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(result,is.list,TRUE))
if (length(bad)) stop(result[[bad[1]]])
fits <- lapply(result,"[[","fits")
names(fits) <- names(jobs)

# 3. Compute matched group contrasts inside each screen. Distinguish
# between-pool uncertainty and a chromosome omission interval.
summary <- side_intervals(fits,jobs)
print(filter(summary,group=="gain",method=="strong",rule=="all1",chemical=="H_per_T",
             effect=="adult",weight=="age") %>% select(endpoint,value,lo,hi,pool_lo,pool_hi))
saveRDS(fits,file.path(evoc_tables,"partition_omissions.rds"))
write_precise(bind_rows(lapply(result,"[[","support")),file.path(evoc_tables,"partition_support.tsv.gz"))
write_precise(bind_rows(lapply(result,"[[","observed")),file.path(evoc_tables,"partition_slots.tsv.gz"))
write_precise(summary,file.path(evoc_tables,"partition.tsv.gz"))
cat(nrow(summary),"conditional estimates in",evoc_tables,"\n")
