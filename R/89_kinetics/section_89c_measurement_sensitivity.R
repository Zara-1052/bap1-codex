# 89_kinetics/section_89c_measurement_sensitivity.R
# How much do unknown modification types and control errors matter?
# Unit is a three-component pool composition for each group and omission.
# Inputs from 89b are pool_means.tsv.gz and from 47u calibration_rates.rds.
# Outputs in 89_kinetics/tables are matrices.tsv and states.tsv.gz.
# Working directory is research/R
# Rscript 89_kinetics/section_89c_measurement_sensitivity.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "89_kinetics/tables"
observed <- data.table::fread(file.path(tables,"pool_means.tsv.gz"),data.table=FALSE,
                              colClasses=c(sex="character"))
rates <- readRDS("47_progression/tables/calibration_rates.rds")
pools <- read.delim("45_acquisition/tables/libraries.tsv")
sensitivity <- c("at_least_20","at_least_10","at_least_30","n5_all","n10","no_mask",
                 "k4_and_ring","k4_without_ring","ac_down","ac_up","no_ub_ring",
                 "atac_gain","atac_loss","ring_gain","ub_gain","h_up","h_down")
stopifnot(identical(rates$sample_id,pools$sample_id),
          all(observed$sample_id==pools$sample_id[observed$offset+1L]))

# 1. In the main analysis T is the typed sum M+H. U is the remainder of
# 100 percent. It can include untyped modifications and oxidation products.
# The sensitivity assigns every unresolved modified call to one species.
raw <- observed %>% mutate(version="raw",M=mc,H=hmc,U=100-M-H)
selected <- filter(raw,selection %in% sensitivity)
if (min(selected$unresolved) <= -2e-5) stop("Negative unresolved fraction")
all_h <- selected %>% mutate(version="all_unknown_h",H=total-M,U=100-M-H)
all_m <- selected %>% mutate(version="all_unknown_m",M=total-H,U=100-M-H)

# 2. Rows of the assay matrix are source states M,H,U in a pure control.
# Columns are the percentages that would appear in each observational
# class after multiplying a row of DNA percentages by this matrix.
# Replace the adult U rates with the filtered pUC19 estimates from 47u.
p <- rates %>%
  mutate(offset=pools$offset,
         U_to_M=if_else(stage=="adult",Ufiltered_to_M,U_to_M),
         U_to_H=if_else(stage=="adult",Ufiltered_to_H,U_to_H))
assay_matrix <- function(r,missed_to_m) {
  # The spike measures H recovery. Try placing the unrecovered fraction
  # into U and, separately, into M. These limits are assumptions.
  missed <- if (missed_to_m) 1-r$H_to_H else 0
  typed <- rbind(M=c(r$M_to_M,r$M_to_H),H=c(missed,r$H_to_H),U=c(r$U_to_M,r$U_to_H))
  colnames(typed) <- c("M","H")
  result <- cbind(typed,U=1-rowSums(typed))
  if (anyNA(result) || kappa(result,exact=TRUE)>=1.2) {
    print(r)
    stop("Unstable control inversion")
  }
  result
}
print(p[c(1,9),c("sample_id","U_to_M","U_to_H","H_to_H")])
print(assay_matrix(p[9, ],FALSE))

# 3. Estimate the original composition for each library before averaging
# sexes or assignments. A value outside [0,100] stays visible. Section 89f
# flags inadmissible model inputs after forming the group mean.
recover <- function(missed_to_m) {
  version <- if (missed_to_m) "error_missing_to_m" else "error_control"
  measured <- as.matrix(selected[c("M","H","U")])
  corrected <- matrix(NA_real_,nrow(measured),3,dimnames=dimnames(measured))
  parameters <- list()
  for(i in seq_len(nrow(p))) {
    conversion <- assay_matrix(p[i, ],missed_to_m)
    rows <- which(selected$offset==p$offset[i])
    corrected[rows, ] <- measured[rows, ,drop=FALSE] %*% solve(conversion)
    residual <- corrected[rows, ,drop=FALSE] %*% conversion - measured[rows, ,drop=FALSE]
    stopifnot(max(abs(residual)) < 1e-7)
    parameters[[i]] <- data.frame(version,offset=p$offset[i],sample_id=p$sample_id[i],
      source=rownames(conversion),conversion,condition_number=kappa(conversion,exact=TRUE),row.names=NULL)
  }
  result <- selected
  result$version <- version
  result[c("M","H","U")] <- as.data.frame(corrected)
  list(states=result,matrices=bind_rows(parameters))
}
missing_to_u <- recover(FALSE)
missing_to_m <- recover(TRUE)
parameters <- bind_rows(missing_to_u$matrices,missing_to_m$matrices)
states <- bind_rows(raw,all_h,all_m,missing_to_u$states,missing_to_m$states) %>%
  select(direction,selection,version,early,late,omit,stage,sex,offset,sample_id,n,U,M,H)
stopifnot(max(abs(with(states,U+M+H)-100)) < 1e-7)
print(states %>% filter(direction=="loss",selection=="at_least_20",early==1,
                        late==1,stage=="adult_mut",sex=="F",omit=="full") %>%
      select(version,sample_id,U,M,H))
print(states %>% group_by(version) %>% summarise(rows=n(),outside=sum(pmin(U,M,H)<=0)))
write_precise(parameters,file.path(tables,"matrices.tsv"))
write_precise(states,file.path(tables,"states.tsv.gz"))
cat(nrow(states),"per-pool states saved under",tables,"\n")
