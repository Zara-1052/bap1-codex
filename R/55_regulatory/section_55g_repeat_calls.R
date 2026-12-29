# 55_regulatory/section_55g_repeat_calls.R
# When one collection nominates a group, how often are the signs seen again?
# Unit: broad 500 bp window under one DNA screen and a collection-specific rule.
# Inputs: 55f mark changes and depths, 45a DNA, 45l nomination panel, 01a pools.
# Outputs: 55_regulatory/tables/replication*.tsv* and replication_omissions.rds.
# Working directory: research/R
# Rscript 55_regulatory/section_55g_repeat_calls.R

suppressPackageStartupMessages(library(dplyr))
source("55_regulatory/repeat_nominations.R")
tables <- "55_regulatory/tables"
collections <- "55_regulatory/collections"
pools <- dna_pools()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
reference <- readRDS("45_acquisition/tables/windows.rds")

# 1. Recover all windows with at least five CpGs before screening on
# age. This retains the stable and intermediate groups for comparison.
x <- bind_rows(lapply(autosomes,collection_panel,collections=collections))
chr <- match(x$chrom,autosomes)
bin <- chr*1000L+x$start %/% 1000000L
ub <- x$ub_gain & !x$ub_loss
stopifnot(!anyDuplicated(x[c("chrom","start")]),all(x$start<1e9))
position <- match(match(reference$chrom,autosomes)*1e9+reference$start,chr*1e9+x$start)
pooled <- read_responses(x,"pooled","main")$flags
stopifnot(!anyNA(position),all((pooled[position,"k4"] & pooled[position,"ring"])==reference$flag_both),
          all(pooled[position,"ac"]==reference$flag_ac_loss))
cat(nrow(x),"eligible windows across",length(unique(chr)),"chromosomes\n")

# 2. Within the first screen, count all smaller-series nominations before
# asking whether the other series also passes the mark thresholds.
first <- held_profile(x,1,1,pools)
small <- read_responses(x,"small","depth")$flags
large <- read_responses(x,"large","depth")$flags
nominated <- first$age$gain & small[,"k4"] & small[,"ring"] & !small[,"ac"]
print(table(repeated=large[nominated,"k4"] & large[nominated,"ring"],
            acetylation_loss=large[nominated,"ac"]))
print(table(T_down5=first$values[nominated,8],T_up5=first$values[nominated,9]))

# 3. Exchange the two series, then compare fixed depth and no minimum
# with the collection-scaled minimum. Repeat at the original pooled
# thresholds, including the same-Mb and four-way comparisons.
repeat_screen <- function(i) {
  e <- age_folds$early[i]
  a <- age_folds$late[i]
  split <- paste0(e,a)
  observed <- held_profile(x,e,a,pools)
  stopifnot(all(which(observed$age$gain)==position[reference[[paste0("gain",split)]]]))
  results <- list()
  for (source in c("small","large","pooled")) {
    rules <- if (source=="pooled") "main" else c("depth","main","none")
    for (depth in rules) {
      result <- test_collection(x,observed,split,source,depth,chr,bin,ub)
      results[[paste(source,depth)]] <- result
      cat(split,source,depth,nrow(result$records),"arm estimates\n")
    }
  }
  results
}
parts <- parallel::mclapply(1:4,repeat_screen,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
results <- unlist(parts,recursive=FALSE,use.names=FALSE)
collect <- function(key) bind_rows(lapply(results,"[[",key))
members <- collect("members")
support <- collect("support")
omitted <- collect("omitted")
if (!nrow(omitted)) omitted <- support[0,1:6]
records <- collect("records")
estimates <- unlist(lapply(results,"[[","values"),recursive=FALSE,use.names=FALSE)
stopifnot(nrow(records)==length(estimates))

# 4. Average only across complete sets of four DNA screens. Genes and
# windows can recur between screens. Match omissions chromosome by chromosome.
fields <- c("source","depth","age","design","weight","arm")
groups <- split(seq_len(nrow(records)),do.call(paste,records[fields]))
complete <- groups[lengths(groups)==4L]
summaries <- lapply(complete,function(i) {
  stopifnot(setequal(records$split[i],c("11","12","21","22")))
  z <- fold_interval(estimates[i])
  names(z) <- c("endpoint","value","lo","hi","minimum","maximum")
  data.frame(records[i[1],fields],z,row.names=NULL)
})
average <- bind_rows(summaries)
include <- sort(unlist(complete,use.names=FALSE))
point <- do.call(rbind,lapply(estimates[include],function(z) z[1, ,drop=FALSE]))
detail <- data.frame(records[include, ],point,row.names=NULL)
print(average %>% filter(age=="gain",design=="difference",arm=="KR_minus_Ac",
                         weight=="four_states",endpoint=="adult_effect"))
print(average %>% filter(design=="factorial",arm=="interaction",endpoint=="adult_effect"))
saveRDS(list(keys=records,values=estimates),file.path(tables,"replication_omissions.rds"))
write_precise(average,file.path(tables,"replication.tsv.gz"))
write_precise(detail,file.path(tables,"replication_assignments.tsv.gz"))
write_precise(support,file.path(tables,"replication_counts.tsv.gz"))
write_precise(members,file.path(tables,"replication_membership.tsv"))
write_precise(omitted,file.path(tables,"replication_omitted.tsv"))
cat("Saved",nrow(average),"estimates and",nrow(omitted),"omissions in",tables,"\n")
