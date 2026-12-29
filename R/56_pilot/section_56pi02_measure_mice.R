# 56_pilot/section_56pi02_measure_mice.R
# How much of the apparent strand response can be estimated when only one strand was read?
# Unit: a CpG in a pilot mouse under one support and one regional assignment.
# Inputs: 56pi01 chromosome counts, 53g masks, 53j2 end sensitivity, 53d scores.
# Outputs: 56_pilot/products/chr*.rds, tables/pilot_direction.tsv.gz and end_support.tsv.
# Working directory: research/R
# Rscript 56_pilot/section_56pi02_measure_mice.R

suppressPackageStartupMessages(library(dplyr))
source("56_pilot/pilot_moments.R")
dir.create(pilot_products,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1)

# 1. A forward and reverse read together give the desired difference.
# If only one side is present the estimate depends on an external mean
# for that site. Compare the disjoint adult batch, a 50% default and
# the two independently measured age means.
example <- pilot_chromosome("chr19")
observed <- pilot_response(example,1L,normal_reference(example))
i <- head(which(observed$eligible$exactly_one))
print(data.frame(example$sites[i,c("pos","start")],example$pilot[i,1,,"n"],
         observed$response[i,c("pilot_T","control_T","pilot","single_raw","single_adj7","single_adj79")]))
print(vapply(observed$eligible,sum,0L))

# 2. Calculate chromosome sums independently for each mouse. Keep
# the written word and the 21 bp shift distinct. The unselected signed
# measurement uses plus minus reverse regardless of the enzyme scores.
chromosome_fits <- function(chr) {
  data <- pilot_chromosome(chr)
  reference <- normal_reference(data)
  sites <- data$sites
  x <- pilot_design(sites$code,sites$shift)
  rules <- sequence_groups(sites)
  rules$all <- list(keep=rep(TRUE,nrow(sites)),sign=rep(1L,nrow(sites)))
  labels <- products <- locations <- alternatives <- checks <- list()
  for (j in seq_along(pilot_ids)) {
    a <- pilot_response(data,j,reference)
    for (mode in pilot_modes) {
      y <- a$response
      # Omit unavailable endpoints in the summary. The cross-product
      # arrays have one fixed dimension and reserve zero columns for them.
      if (mode %in% paired_only) y[,external_terms] <- 0
      selected <- which(a$eligible[[mode]])
      if (chr=="chr19" && j==1 && mode %in% c("both_strands","single_adjusted")) {
        z <- lm.fit(x[selected,],y[selected,"pilot"])
        fit <- solve(crossprod(x[selected,]),crossprod(x[selected,],y[selected,"pilot"]))
        stopifnot(max(abs(z$coefficients-fit))<1e-7)
        print(z$coefficients)
      }
      for (group in c(pilot_base,pilot_groups)) {
        screens <- if (group %in% pilot_base) "00" else paste0(1:2,3L-pilot_batch[j])
        for (screen in screens) {
          i <- pilot_rows(data,j,mode,group,screen,a$eligible)
          info <- data.frame(chrom=chr,sample=pilot_ids[j],batch=pilot_batch[j],
                  genotype=if (j<=2L) "control" else "mutant",mode,group,screen)
          # Retain a separate end definition only for the two P20 groups.
          if (group %in% c("P20_high","P20_low")) {
            other <- pilot_rows(data,j,mode,group,screen,a$eligible,TRUE)
            checks[[length(checks)+1L]] <- data.frame(info,original=length(i),restored=length(other),
                     added=length(setdiff(other,i)),removed=length(setdiff(i,other)))
            if (!identical(other,i)) {
              key <- paste(pilot_ids[j],mode,group)
              alternatives[[key]] <- list(info=info,rows=other,
                  result=if (length(other)) pilot_contributions(x,y,rules,other) else NULL)
            }
          }
          if (!length(i)) next
          k <- length(labels)+1L
          labels[[k]] <- data.frame(info,n=length(i),index=k-1L)
          locations[[k]] <- i
          products[[k]] <- pilot_contributions(x,y,rules,i)
        }
      }
    }
  }
  labels <- bind_rows(labels)
  result <- list(labels=labels,rows=locations,matrix=simplify2array(lapply(products,"[[","matrix")),
               signed=simplify2array(lapply(products,"[[","signed")),alternatives=alternatives)
  saveRDS(result,file.path(pilot_products,paste0(chr,".rds")))
  cat(chr,nrow(labels),"measured combinations,",length(alternatives),"with endpoint differences\n")
  list(labels=labels,changes=bind_rows(checks))
}

# 3. Preserve the archive's chromosome order, including the index
# within each chromosome and the combined zero-based row number.
parts <- parallel::mclapply(autosomes,chromosome_fits,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])
samples <- bind_rows(lapply(parts,"[[","labels")) %>% mutate(row=row_number()-1L)
changes <- bind_rows(lapply(parts,"[[","changes"))
print(samples %>% filter(group=="all") %>% group_by(sample,mode) %>% summarize(n=sum(n),.groups="drop"))
print(subset(changes,added+removed>0))
write_precise(samples,file.path(pilot_folder,"pilot_direction.tsv.gz"))
write_precise(changes,file.path(pilot_folder,"end_support.tsv"))
cat(nrow(samples),"coefficient and orientation panels in",pilot_products,"\n")
