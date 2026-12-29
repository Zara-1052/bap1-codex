# 56_cortex/section_56cx05_individual_libraries.R
# Does either individual cKO pool account for the P39 change?
# Unit: a cortical sample on positions selected by an independent control subset.
# Inputs: 56cx01 counts, 56cx02 positions and 56cx03 reported stage means.
# Outputs: 56_cortex/tables/cortical_libraries.tsv and independent_support.tsv,
# library_products.rds for the two complementary assignments.
# Working directory: research/R
# Rscript 56_cortex/section_56cx05_individual_libraries.R

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})
source("56_cortex/cortical_effects.R")
data.table::setDTthreads(1L)
screens <- c("11","22")
science <- filter(read_cortex_table("splits"),rule=="paired1",group=="gain",mode=="fit",metric=="A")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
controls <- li_samples[c(1:2,5:10)]

# 1. Reconstruct the gain rule with the library names. Count
# coverage independently from the two strands of every control.
# Sum the eight control fractions by window using a grouped table.
library_contributions <- function(chr) {
  x <- cortical_calls(chr)
  calls <- x$calls
  total <- calls[,,1,]+calls[,,2,]
  n <- total[,,"n"]
  qualified <- rowSums(n[,li_samples[1:2]]<5L)==0L & rowSums(n[,li_samples[5:10]]<2L)==0L
  paired <- rowSums(calls[,,,"n"]==0L)==0L
  region <- x$sites$region
  data <- as.data.table(100*total[qualified,controls,"m"]/n[qualified,controls])
  data$window <- region[qualified]
  means <- data[,lapply(.SD,mean),by=window]
  windows <- means$window
  grouped <- as.matrix(means[,controls,with=FALSE])
  count <- tabulate(region[qualified],nrow(x$windows))
  use <- qualified & paired & x$windows$wide[region] & count[region]>=5L
  test <- read_cortex_sums(chr)
  design <- test$design
  support <- grams <- list()
  for (screen in screens) {
    early <- as.integer(substr(screen,1,1))
    late <- as.integer(substr(screen,2,2))
    select <- li_samples[seq.int(4L+early,10L,by=2L)]
    age <- grouped[,li_samples[late]]-rowMeans(grouped[,select])
    gain <- rep(FALSE,nrow(x$windows))
    gain[windows] <- age>=20
    for (source in label_sources) {
      flag <- if (source=="cortex") gain else x$cerebellum[[paste0("gain",screen)]]
      i <- which(use & flag[region])
      row <- which(design$rule=="paired1" & design$group=="gain" &
                    design$tissue==source & design$split==screen)
      if (length(row)!=1L || !identical(i,test$indices[[row]])) {
        print(head(setdiff(i,test$indices[[row]])))
        print(head(setdiff(test$indices[[row]],i)))
        stop(chr," ",source," screen ",screen," independent coverage mismatch")
      }
      # Retain unaveraged fractions to estimate one slope for each
      # library. The design has seven columns and 24 outcome columns.
      raw <- calls[i,,,"m"]/calls[i,,,"n"]
      predictors <- cortex_scores(x$sites[i,])$x
      basis <- cbind(predictors,100*(raw[,,1]-raw[,,2]),50*(raw[,,1]+raw[,,2]))
      tag <- paste(screen,source)
      grams[[tag]] <- crossprod(basis)
      support[[tag]] <- data.frame(split=screen,tissue=source,chrom=chr,sites=length(i),windows=n_distinct(region[i]))
    }
  }
  cat(chr,"matched complete positions in four selections\n")
  list(products=grams,support=bind_rows(support))
}
blocks <- parallel::mclapply(autosomes,library_contributions,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(blocks,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",blocks[[bad[1]]])
coverage <- bind_rows(lapply(blocks,"[[","support"))
write_precise(coverage,file.path(cortex_tables,"independent_support.tsv"))
saveRDS(lapply(blocks,"[[","products"),file.path(cortex_tables,"library_products.rds"))

# 2. Verify the earlier stage average before displaying the individual
# estimates. Only the unused P0 and P39 controls enter these rows.
rows <- list()
for (screen in screens) for (source in label_sources) {
  key <- paste(screen,source)
  sum_products <- Reduce("+",lapply(blocks,function(x) x$products[[key]]))
  slopes <- qr.solve(sum_products[1:7,1:7],sum_products[1:7,8:19])[2,]
  raw <- sum_products[1,20:31]/sum_products[1,1]
  held <- cortical_roles(screen)$test
  for (stage in names(held)) {
    k <- held[[stage]]
    expected <- filter(science,tissue==source,split==screen,contrast==stage)
    stopifnot(nrow(expected)==1L,abs(mean(slopes[k])-expected$value)<1e-7)
    rows[[length(rows)+1L]] <- data.frame(split=screen,tissue=source,stage,library=li_samples[k],
           sites=sum_products[1,1],mean_T=as.numeric(raw[k]),slope=as.numeric(slopes[k]))
  }
}
individual <- bind_rows(rows)
print(filter(individual,stage=="P39_mutant"))
write_precise(individual,file.path(cortex_tables,"cortical_libraries.tsv"))
cat(nrow(individual),"library estimates in",cortex_tables,"\n")
