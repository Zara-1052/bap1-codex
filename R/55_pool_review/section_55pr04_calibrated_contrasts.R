# 55_pool_review/section_55pr04_calibrated_contrasts.R
# Is the direction of the adult genotype change sensitive to whole-pool exchanges?
# Unit: one evaluation sex within a discovery and calibration assignment, split by arm.
# Inputs: 55pr01 grid and 55pr03 reselected sites and age predictions.
# Outputs: calibrated/weight_*.rds, tables/calibrated_swaps.tsv.gz and calibration_quality.tsv.
# Working directory: research/R
# Rscript 55_pool_review/section_55pr04_calibrated_contrasts.R

source("55_pool_review/calibrated_labels.R")
folder <- "55_pool_review/calibrated"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
design <- read.delim(file.path(pool_tables,"calibration_designs.tsv"))
grid <- read_grid()

# 1. For each test sex use the other sex's remaining P12 and adult
# controls as calibration targets. Reversing the adult labels there
# changes which predicted T and H values determine common support.
test_design <- function(j) {
  e <- design$P12[j]
  a <- design$adult[j]
  discovery_bits <- c(design$female[j],design$male[j])
  fit <- readRDS(file.path(folder,paste0(design$name[j],".rds")))
  young <- by_pair("P12",integer(4L))[slots(3L-e),]
  adult <- by_pair("adult",integer(4L))[slots(3L-a),]
  keep <- which(grid$disjoint[fit$rows])
  rows <- fit$rows[keep]
  x <- grid[rows,]
  dna <- dna_states(x)
  sequence <- as.matrix(x[sequence_features])
  comparisons <- quality <- list()
  for (sex in 1:2) {
    test <- c("F","M")[sex]
    calibrate_young <- young[3L-sex,"control"]
    for (exchange in 0:1) {
      calibrate_late <- adult[3L-sex,1L+exchange]
      index <- match(c(calibrate_young,calibrate_late),fit$targets)
      stopifnot(!anyNA(index))
      pred <- fit$predictions[keep,c(index,index+length(fit$targets))]
      # 2. Match the disjoint chromatin groups on predicted T and
      # H states, their quadratic terms and local sequence features.
      # Fit a separate stratum intercept with a common slope vector.
      balanced <- balance_labels(pred,sequence,x$kr)
      name <- paste("weight",paste0(e,a),bit_word(discovery_bits),test,exchange,sep="_")
      saveRDS(c(list(rows=rows),balanced),file.path(folder,paste0(name,".rds")))
      quality[[name]] <- data.frame(name,early=e,adult=a,test_sex=test,
            early_column=calibrate_young,late_column=calibrate_late,balanced$diagnostics)
      # 3. Only the two test columns in the adult pair now remain.
      # Switching those labels changes the response without changing
      # any eligibility, fitted value or weight in this comparison.
      for (reverse in 0:1) {
        bits <- integer(4)
        bits[slots(a)] <- discovery_bits
        bits[slots(3L-a)[3L-sex]] <- exchange
        bits[slots(3L-a)[sex]] <- reverse
        test_y <- young[sex,]
        test_a <- adult[sex,c(1L+reverse,2L-reverse)]
        used <- c(fit$discovery,calibrate_young,calibrate_late,test_y,test_a)
        stopifnot(length(unique(used))==10L)
        for (arm in 1:2) {
          result <- measure_contrast(dna,test_y,test_a,balanced$weights[arm,])
          comparisons[[length(comparisons)+1L]] <- data.frame(early_bits="0000",adult_bits=bit_word(bits),
                P12=e,adult=a,test_sex=test,n=length(fit$rows),max_imbalance=balanced$diagnostics$max_standardized,
                arm=arms[arm],result)
        }
      }
    }
  }
  cat(design$name[j],length(comparisons),"comparisons\n")
  list(values=dplyr::bind_rows(comparisons),diagnostics=dplyr::bind_rows(quality))
}
parts <- parallel::mclapply(seq_len(nrow(design)),test_design,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(design$name[bad[1]]," ",parts[[bad[1]]])
observed <- dplyr::bind_rows(lapply(parts,"[[","values"))
diagnostics <- dplyr::bind_rows(lapply(parts,"[[","diagnostics"))
stopifnot(nrow(observed)==16L*4L*4L,all(table(observed$adult_bits,observed$arm)==8L))
print(subset(observed,adult_bits=="0000"))
write_precise(observed,file.path(pool_tables,"calibrated_swaps.tsv.gz"))
write_precise(diagnostics,file.path(pool_tables,"calibration_quality.tsv"))
cat("Saved",nrow(observed),"arm effects and",nrow(diagnostics),"weight fits in",pool_tables,"\n")
