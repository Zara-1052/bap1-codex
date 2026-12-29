# 58_evoc/section_58m_chromosome_scaling.R
# Does a general attenuation of normal strand gaps also explain the changes at gains?
# Unit: one withheld chromosome and one sex-specific evaluation in each screen.
# Inputs: 58g paired data and designs and 56a gain and random background labels.
# Outputs: tables/scale.tsv, scale_training.tsv, scale_tests.tsv and scale_folds.rds.
# Working directory: research/R
# Rscript 58_evoc/section_58m_chromosome_scaling.R

suppressPackageStartupMessages(library(dplyr))
source("58_evoc/paired_assays.R")
source("58_evoc/scale_fits.R")
data <- paired_strands()
jobs <- chemical_assignments()
x <- data$design
strong <- side_definitions(x)$strong
supported <- data$common>=1
chrom <- data$chrom
assignments <- c("11","12","21","22")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
data.table::setDTthreads(1L)

# 1. Train in the random background, optionally excluding every
# normal gain in this screen. The sequence slope and cross-sex
# profile factors ask different questions. Also retain unscaled data.
one_screen <- function(screen) {
  groups <- screen_sites(data$panel,screen)
  gain <- data$panel[[paste0("gain",screen)]]
  random <- data$panel$background
  training <- list(other=random & !gain,random=random)
  targets <- c(groups[evoc_groups],list(random_gain=random & gain,random_non_gain=random & !gain))
  pools <- sapply(c("F","M"),function(sex) jobs[[paste0(screen,sex)]]$test[c(1,3,4)])
  # Select the four adult columns *after* fixing the site dimension.
  # Mixing advanced subscripts changed these axes in the first run.
  columns <- as.vector(pools[2:3,])
  fitted <- records <- scores <- list()
  for (background in names(training)) {
    train <- which(training[[background]] & supported)
    y <- data$value[train,columns,,"T",drop=FALSE]
    stopifnot(all(dim(y)==c(length(train),4,2,1)))
    for (k in seq_along(columns)) stopifnot(all(y[,k,,1]==data$value[train,columns[k],,"T"]))
    scales <- train_factors(x[train,],y[,,1,1]-y[,,2,1],chrom[train])
    for (method in names(scales)) {
      name <- paste(screen,background,method,sep="_")
      fitted[[name]] <- scales[[method]]
      scores[[name]] <- data.frame(background,method,screen=as.integer(screen),chrom=1:19,
          value=scales[[method]][1,],training=length(train)-tabulate(chrom[train],19))
    }

    # 2. Evaluate against the same genotype measurements at the
    # held locations. The timing products use strong sites only.
    for (group in names(targets)) {
      i <- which(supported & targets[[group]])
      sub <- i[strong$keep[i]]
      sign <- 1-2*strong$reverse[sub]
      for (sex in c("F","M")) {
        id <- pools[,sex]
        gap <- data$value[i,id[2:3],1,"T"]-data$value[i,id[2:3],2,"T"]
        gram <- chromosome_grams(x[i,],gap,chrom[i])
        products <- age_products(chrom[sub],data$value[sub,id,,,drop=FALSE],sign)
        n <- as.vector(folds%*%products[,"n"])
        for (method in names(scales)) {
          scale <- scales[[method]]
          v <- list(A_after_scale=after_scale(gram,scale),
                    multiplier=as.vector((folds*scale)%*%products[,"n"])/n)
          for (field in c("T","H","M")) {
            observed <- as.vector(folds%*%products[,paste0("observed_",field)])
            basis <- as.vector((folds*scale)%*%products[,paste0("basis_",field)])
            v[[paste0("residual_",field)]] <- (observed-basis)/n
            if (method=="original") {
              v[[paste0("observed_",field)]] <- observed/n
              v[[paste0("basis_",field)]] <- basis/n
            }
          }
          if (method=="original")
            v$common_T_H <- v$observed_T*v$basis_H-v$observed_H*v$basis_T
          records[[length(records)+1L]] <- data.frame(screen=as.integer(screen),group,background,method,
                    sex,n=length(i),strong=length(sub),omit=0:19,as.data.frame(v))
        }
      }
    }
  }
  cat(screen,length(records),"tests\n")
  list(training=bind_rows(scores),folds=fitted,records=bind_rows(records))
}
result <- parallel::mclapply(assignments,one_screen,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(result,is.list,TRUE))
if (length(bad)) stop(result[[bad[1]]])
training <- bind_rows(lapply(result,"[[","training"))
predictions <- bind_rows(lapply(result,"[[","records"))

# 3. The entire set of scaling factors is re-estimated with each
# autosome omitted. Average over the eight assignments within fold.
summary <- predictions %>%
   tidyr::pivot_longer(-c(screen,group,background,method,sex,n,strong,omit),
                       names_to="stat",values_to="estimate",values_drop_na=TRUE) %>%
   group_by(group,background,method,stat,omit) %>% summarize(n=n(),value=mean(estimate),.groups="drop")
stopifnot(all(summary$n==8))
estimates <- summary %>% group_by(group,background,method,stat) %>%
   summarize(half=qt(.975,18)*sqrt(18/19*sum((value[omit>0]-mean(value[omit>0]))^2)),
        value=value[omit==0],lo=value-half,hi=value+half,.groups="drop") %>% select(-half)
print(filter(estimates,background=="other",stat=="A_after_scale",group %in% c("gain","gain_KR","gain_Aclow")))
saveRDS(list(scales=do.call(c,lapply(result,"[[","folds")),values=predictions),
        file.path(evoc_tables,"scale_folds.rds"))
write_precise(training,file.path(evoc_tables,"scale_training.tsv"))
write_precise(select(filter(predictions,omit==0),-omit),file.path(evoc_tables,"scale_tests.tsv"))
write_precise(estimates,file.path(evoc_tables,"scale.tsv"))
cat(nrow(estimates),"cross-chromosome estimates in",evoc_tables,"\n")
