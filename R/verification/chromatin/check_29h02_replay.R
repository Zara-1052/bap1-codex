source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
# Only the pooled weights were in the source. Require identical
# selection order, balanced dimensions, and positivity at each step
# of an isolated fit. Allow 1e-10 weight and 2e-13 RNA-value gaps.
source("29_timing/age_panels.R")
out <- timing_root
archive <- Sys.getenv("BAP1_TIMING_REPLAY")
if (!nzchar(archive)) stop("Run replay_29h02.py with a fresh BAP1_TIMING_REPLAY")
meta <- record(archive,"designs.tsv",chars=c("assignment","baseline","validation"))
groups <- new("timing_populations.tsv.gz")
fits <- readRDS(file.path(out,"timing_assignments.rds"))
full <- timing_cohort()
panels <- readRDS(file.path(out,"timing_k36.rds"))
slots <- k36_roles()
audit <- list()
for (pop in unique(groups$population)) {
  q <- groups[population==pop]
  d <- full[q$index]
  x <- record(archive,paste0(pop,".tsv"))
  stopifnot(identical(d$landmark,x$landmark))
  compare_tables(paste0("29h02_replay_",pop),d[,.(landmark,chrom,center,rna_held,rna_baseline)],x,
          "landmark",c("rna_held","rna_baseline"),atol=2e-13)
  for (i in which(meta$population==pop)) {
    row <- meta[i]
    name <- paste(pop,row$rule,sep="_")
    weights <- fits[[name]][[row$split+1L]]
    n <- row$n
    values <- readBin(file.path(archive,paste0(row$index,".bin")),"double",n=n*4L+1L,endian="little")
    stopifnot(length(values)==n*4L,nrow(weights)==n)
    before <- matrix(values,ncol=4L)
    stopifnot(all(before[,1L]==weights$index),all(before[,2L]==weights$upper),
              all((before[,3L]>0)==(weights$high>0)),all((before[,4L]>0)==(weights$low>0)))
    gap <- abs(before[,3:4]-as.matrix(weights[,.(high,low)]))
    stopifnot(max(gap)<1e-10)
    if (row$split==0L) {
      ctrl <- slots[[1L]]$control
      d[,k36_baseline:=ordered_mean(panels$k36me2[q$index,1L,ctrl])]
      d[,tri_baseline:=ordered_mean(panels$k36me3[q$index,1L,ctrl])]
      cols <- paste(colnames(timing_design(d[weights$index],row$rule)),collapse=",")
    }
    stopifnot(cols==row$columns)
    largest <- (which.max(gap)-1L)%%n+1L
    audit[[i]] <- data.table(population=pop,rule=row$rule,split=row$split,n=n,weight_gap=max(gap),
                        landmark=q$landmark[weights$index[largest]])
  }
}
checks <- rbindlist(audit)
print(checks[,.(splits=.N,n=sum(n),max_gap=max(weight_gap)),by=population])
write_precise(checks,"verification/chromatin/fields/29h02_individual.tsv")
