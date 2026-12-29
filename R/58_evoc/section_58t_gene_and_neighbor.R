# 58_evoc/section_58t_gene_and_neighbor.R
# After matching exact sequence, does a gene's direction or a neighboring CpG orient the gap?
# Unit: a stratum containing sites with opposite directions in the same selection.
# Inputs: 58q gene and local sequence assignments, 58c measurements and 56a screens.
# Outputs: tables/specific_other{,_support}.tsv.gz, matching_keys.rds and specific_other_fits.rds.
# Working directory: research/R
# Rscript 58_evoc/section_58t_gene_and_neighbor.R

suppressPackageStartupMessages(library(dplyr))
source("58_evoc/specificity_inputs.R")
data <- specificity_data()
jobs <- chemical_assignments()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
data.table::setDTthreads(1L)
ctx <- data$context

# 1. A gene on plus or a nearer CpG to the right has sign +1.
# An equally close neighbor on each side has sign zero and is
# excluded. Distances are between C coordinates, not spacer widths.
directions <- list()
for (label in c("expressed","low_counts","intermediate"))
   directions[[paste0("gene_",label)]] <- ifelse(ctx$group==label,ctx$coding,0L)
offsets <- list(c(11,14),11,14,c(7,8),c(10,12,13,15),16:18,9:15)
for (distances in offsets) {
  tag <- paste(c("distance",distances),collapse="_")
  directions[[tag]] <- ifelse(abs(ctx$neighbor) %in% distances,sign(ctx$neighbor),0)
}
# 2. Match the octamer, its central four bases alone or octamer
# plus one of five additional-CpG density bins. The central CG is fixed.
base <- function(position) match(substr(ctx$word,position,position),c("A","C","G","T"))-1L
density <- findInterval(ctx$count200,c(2L,4L,8L,16L))
words <- list("8"=data$panel$code,"4"=4L*base(3)+base(6),"8gc"=data$panel$code+4096L*density)
saveRDS(list(words=words,sign=directions),file.path(evoc_tables,"matching_keys.rds"))

# 3. Inspect a common word. Both directions get the smaller
# count. The coding-minus-template estimate is half the difference
# in plus-minus gaps. This scaling also applies to neighbor direction.
sites <- screen_sites(data$panel,"11")$gain & data$common>=1L & directions$gene_expressed!=0
sizes <- table(words[["8"]][sites],directions$gene_expressed[sites])
i <- which.min(abs(pmin(sizes[,1],sizes[,2])-10))
print(sizes[i,,drop=FALSE])
print(head(ctx[sites & words[["8"]]==as.integer(rownames(sizes)[i]),c("chrom","start","word","strand","ensembl")]))

# 4. Recompute the common strata and their mass at each omission.
# Preserve support records even if total matched mass falls below 35.
one_screen <- function(job) {
  sets <- screen_sites(data$panel,job$screen)
  y <- side_outcomes(data,job)
  fits <- support <- list()
  for (group in c("gain","loss","stable","background")) {
    eligible <- sets[[group]] & data$common>=1L
    for (name in names(directions)) {
      sign <- directions[[name]]
      chosen <- eligible & sign!=0
      if (!any(chosen)) next
      for (k in names(words)) {
        method <- paste(name,k,sep="_")
        key <- data.frame(group,method,screen=as.integer(job$screen),sex=job$sex,dyads=sum(chosen))
        fit <- balanced_gap(words[[k]],sign,chosen,y,data$chrom)
        if (is.null(fit)) {
          support[[length(support)+1L]] <- data.frame(key,low=TRUE)
        } else {
          support[[length(support)+1L]] <- data.frame(key,fit$support,low=FALSE)
          fits[[paste(group,method,"gap")]] <- specific_fit(group,method,"gap",fit$values)
        }
      }
    }
  }
  cat(job$screen,job$sex,length(fits),"of",length(support),"matched comparisons retained\n")
  list(fits=fits,support=bind_rows(support))
}
runs <- parallel::mclapply(jobs,one_screen,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(runs,is.list,TRUE))
if (length(bad)) stop(runs[[bad[1]]])
summary <- summarize_specific(lapply(runs,"[[","fits"),jobs)
print(filter(summary,group=="gain",field=="T",effect %in% c("adult_ctrl","adult"),
         method %in% c("gene_expressed_8","distance_11_14_8")))
saveRDS(runs,file.path(evoc_tables,"specific_other_fits.rds"))
write_precise(bind_rows(lapply(runs,"[[","support")),file.path(evoc_tables,"specific_other_support.tsv.gz"))
write_precise(summary,file.path(evoc_tables,"specific_other.tsv.gz"))
cat(nrow(summary),"sequence-matched estimates in",evoc_tables,"\n")
