# 29_contacts/section_29p08_partner_contacts.R
# How strong is each P7 contact in the lab mice, compared with its shifted controls?
# Unit    a physical pair of 5 kb bins in one age, library and normalization
# Inputs  29p06 geometry, 29p07 sites and 32b, h and i2 cis maps
# Outputs 29_contacts/tables/ pif_contacts_training.rds and pif_contacts_holdout.rds
# Working directory research/R
# Rscript 29_contacts/section_29p08_partner_contacts.R

library(data.table)
setDTthreads(1L)
source("29_contacts/partner_controls.R")
sites <- readRDS(file.path(p7_tables,"pif_sites.rds"))
visible <- readRDS(file.path(p7_tables,"pif_complete_grids.rds"))
curves <- lab_expected()
groups <- c("training","holdout")
controls <- c("same","bait","partner")
pairs <- unique(sites[,.(key,chrom,bait,partner,scope)])
stopifnot(!anyDuplicated(pairs$key),!any(pairs$chrom=="chr9"))
print(pairs[,.N,by=scope])

# 29p08.1  Divide each of nine pixels by its own distance expectation ----
# A shift along either axis changes separation. Average pixel ratios
# with equal weights. Preserve both the unweighted counts and the
# center-only ratio for a separate check.
window_mean <- function(a,b,band,w,base) {
  n <- length(a)
  stopifnot(n==length(b))
  total <- integer(n)
  mean_oe <- numeric(n)
  for (x in -1:1) for (y in -1:1) {
    i <- a+x
    j <- b+y
    lag <- abs(i-j)
    raw <- band[cbind(pmin(i,j)+1L,lag+1L)]
    oe <- raw*w[i+1L]*w[j+1L]/base[lag+1L]
    total <- total+raw
    mean_oe <- mean_oe+oe/9
    if (x==0L && y==0L) center <- oe
  }
  stopifnot(all(is.finite(mean_oe)),min(mean_oe)>=0)
  data.table(oe=mean_oe,central=center,raw=total)
}
example <- pairs[1]
band <- lab_band("adult",contact_samples[1],example$chrom)
weights <- lab_weights("adult","ice")[chrom==example$chrom]
expected <- distance_profile(curves,"adult",contact_samples[1],example$chrom,"ice")
print(example)
print(window_mean(example$bait,example$partner,band,weights$ctrl_M1_weight,expected$expected))

# 29p08.2  Shift the same endpoints in all libraries ----
# Positions rejected in 29p06 have no influence on the mean.
# The relative coverage measure belongs to the partner bin alone.
moving_mean <- function(control,band,w,base) {
  ok <- control$keep
  output <- matrix(NA_real_,nrow(ok),ncol(ok))
  output[ok] <- window_mean(control$a[ok],control$b[ok],band,w,base)$oe
  rowMeans(output,na.rm=TRUE)
}
for (group in groups) {
  geometry <- pairs[scope==group]
  stages <- list()
  for (stage in age_levels) {
    weights <- setNames(lapply(map_schemes,function(method) lab_weights(stage,method)),map_schemes)
    rows <- list()
    for (chr in unique(geometry$chrom)) {
      chosen <- geometry[chrom==chr]
      eligible <- visible[[chr]]
      stopifnot(all(eligible[chosen$bait+1L]),all(eligible[chosen$partner+1L]))
      local <- lapply(weights,function(x)x[chrom==chr])
      shifted <- setNames(lapply(controls,function(k) shifted_pairs(chosen,eligible,k)),controls)
      for (sample_id in contact_samples) {
        counts <- lab_band(stage,sample_id,chr)
        for (method_id in map_schemes) {
          here <- local[[method_id]]
          stopifnot(nrow(counts)==nrow(here))
          w <- here[[paste0(sample_id,"_weight")]]
          base <- distance_profile(curves,stage,sample_id,chr,method_id)$expected
          measured <- window_mean(chosen$bait,chosen$partner,counts,w,base)
          measured[,coverage:=here[[paste0(sample_id,"_scaled")]][chosen$partner+1L]]
          stopifnot(all(between(measured$coverage,.2,4)))
          for (name in controls) {
            background <- moving_mean(shifted[[name]],counts,w,base)
            measured[,(paste0("bg_",name)):=background]
          }
          rows[[paste(chr,sample_id,method_id)]] <- cbind(chosen[,.(key)],age=stage,method=method_id,
                                                         sample=sample_id,measured)
        }
      }
      cat(group,stage,chr,nrow(chosen),"pairs measured in all six libraries\n")
    }
    # Preserve the source's normalization, chromosome and library order.
    stage_rows <- rbindlist(rows)
    stages[[stage]] <- stage_rows[order(match(method,map_schemes))]
  }
  observed <- rbindlist(stages)
  stopifnot(!anyNA(observed),!anyDuplicated(observed,by=c("key","age","method","sample")),
            nrow(observed)==nrow(geometry)*length(age_levels)*length(contact_samples)*length(map_schemes))
  print(observed[,.(n=.N,empty=sum(raw==0L)),by=.(age,method)])
  file <- file.path(p7_tables,paste0("pif_contacts_",group,".rds"))
  saveRDS(observed,file)
  cat("Saved paired focal and shifted contacts in",file,"\n")
}
