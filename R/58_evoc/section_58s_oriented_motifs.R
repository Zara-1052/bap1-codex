# 58_evoc/section_58s_oriented_motifs.R
# Does a signed prediction from cellular TET3 observations transfer to neuronal 5hmCG?
# Unit: the plus-minus gap at one dyad after orienting its central four bases or sequence score.
# Inputs: 58q annotated contexts and alternative scores, 58c counts and 56a screens.
# Outputs: tables/specific_sides{,_support}.tsv.gz and specific_sides_fits.rds.
# Working directory: research/R
# Rscript 58_evoc/section_58s_oriented_motifs.R

suppressPackageStartupMessages(library(dplyr))
source("58_evoc/specificity_inputs.R")
data <- specificity_data()
jobs <- chemical_assignments()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
data.table::setDTthreads(1L)

# 1. Compare each four-base word with its reverse complement.
# The three contrasts are specified independently of the observed
# direction in these samples. CCGT is the comparator for the others.
core <- substr(data$context$word,3,6)
reverse <- c(ACGA="TCGT",CCGA="TCGG",CCGT="ACGG")
a <- data$scores[,"A"]
other <- data$scores[,"A2"]
direction <- list(Astrong=ifelse(abs(a)>=2,sign(a),0),
                 A2strong=ifelse(abs(other)>=2,sign(other),0),
                 weakT3_strongA=ifelse(abs(a)>=2 & data$quiet,sign(a),0))
for (name in names(reverse))
  direction[[name]] <- (core==name)-(core==reverse[[name]])
print(table(core=core[direction$ACGA!=0],orientation=direction$ACGA[direction$ACGA!=0]))

# 2. A word contrast needs 50 sites after every chromosome
# omission. Multiply the gaps by the chosen sign before averaging.
one_screen <- function(job) {
  sets <- screen_sites(data$panel,job$screen)
  y <- side_outcomes(data,job)
  fits <- support <- list()
  for (group in specific_groups) {
    eligible <- sets[[group]] & data$common>=1L
    for (name in names(direction)) {
      sign <- direction[[name]]
      i <- which(eligible & sign!=0)
      ch <- data$chrom[i]
      support[[length(support)+1L]] <- data.frame(group,method=name,screen=as.integer(job$screen),
                    sex=job$sex,dyads=length(i),plus=sum(sign[i]>0))
      if (length(i)-max(tabulate(ch,19))<50L) next
      total <- omit_sums(ch,cbind(n=1,y[i,]*sign[i]))
      values <- total[,-1]/total[,1]
      fits[[paste(group,name,"gap")]] <- specific_fit(group,name,"gap",values)
    }
    # Subtract paired estimates before computing the omission interval.
    compare <- fits[[paste(group,"CCGT gap")]]
    if (is.null(compare)) next
    for (name in c("ACGA","CCGA")) {
      value <- fits[[paste(group,name,"gap")]]
      if (is.null(value)) next
      tag <- paste0(name,"_minus_CCGT")
      fits[[paste(group,tag,"gap")]] <- specific_fit(group,tag,"gap",value$values-compare$values)
    }
  }
  cat(job$screen,job$sex,length(fits),"motif contrasts\n")
  list(fits=fits,support=bind_rows(support))
}
runs <- parallel::mclapply(jobs,one_screen,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(runs,is.list,TRUE))
if (length(bad)) stop(runs[[bad[1]]])
summary <- summarize_specific(lapply(runs,"[[","fits"),jobs)
print(filter(summary,group=="gain",field=="H",effect=="adult_ctrl"))
saveRDS(runs,file.path(evoc_tables,"specific_sides_fits.rds"))
saveRDS(direction,file.path(evoc_tables,"motif_directions.rds"))
write_precise(bind_rows(lapply(runs,"[[","support")),file.path(evoc_tables,"specific_sides_support.tsv.gz"))
write_precise(summary,file.path(evoc_tables,"specific_sides.tsv.gz"))
cat(nrow(summary),"oriented word estimates in",evoc_tables,"\n")
