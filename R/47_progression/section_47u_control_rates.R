# 47_progression/section_47u_control_rates.R
# Which misclassification rates can be estimated from assay controls?
# Unit: one library, with three known classes of control DNA.
# Inputs: 01 library sources, 50c pUC19 rates, DUET definitions,
# adult lambda CG counts and both summary CSVs.
# Outputs: 47_progression/tables/calibration_{inputs,rates}.tsv and
# calibration_rates.rds. Working directory: research/R
# Rscript 47_progression/section_47u_control_rates.R

suppressPackageStartupMessages(library(dplyr))
source("shared/decimal_input.R")
source("shared/precision.R")
library_key <- readRDS("01_measurements/tables/library_qc.rds")
tables <- "47_progression/tables"
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
puc_path <- "50_assay_controls/tables/puc19_samples.tsv"
labels <- c(M_to_M="dqs_lambda_mc_sensitivity",M_to_H="dqs_lambda_hmc_specificity",
            U_to_M="dqs_puc19_mc_specificity",U_to_H="dqs_puc19_hmc_specificity",
            H_to_H="dqs_ss_sq2hmc_percent_hmc_at_hmc")
pd <- reticulate::import("pandas",convert=FALSE)
data.table::setDTthreads(1L)
one <- function(pattern) {
  hits <- Sys.glob(pattern)
  if (length(hits)!=1) stop("Expected one match for ",pattern)
  hits
}

# 1. M, H and U denote methylated, hydroxymethylated and unmodified
# control DNA. A specificity must be complemented to become a false
# positive rate. Preserve the original decimal parser for this step.
folders <- file.path(repos,unique(library_key$pipeline_source))
definitions <- vapply(folders,function(folder) one(file.path(folder,"reports","*Definitions.csv")),"")
for (file in definitions) {
  terms <- readLines(file,warn=FALSE)
  stopifnot(all(vapply(labels,function(x) any(grepl(x,terms,fixed=TRUE)),TRUE)))
}
reports <- lapply(folders,function(folder) {
  file <- one(file.path(folder,"reports","*Summary.csv"))
  reticulate::py_to_r(pd$read_csv(file,usecols=as.list(c("sample_id",unname(labels)))))
})
all <- bind_rows(reports)
stopifnot(!anyDuplicated(all$sample_id))
p <- library_key[c("sample_id","stage","condition","batch","sex")]
values <- all[match(p$sample_id,all$sample_id),]
stopifnot(identical(p$sample_id,values$sample_id))
for (field in names(labels)) {
  rate <- values[[labels[[field]]]]
  p[[field]] <- if (endsWith(labels[[field]],"specificity")) 1-rate else rate
  stopifnot(max(abs(rate-library_key[[labels[[field]]]]))<1e-12)
}

# 2. Chapter 50 reproduces the junction-filtered count estimates.
# It has no P12 controls in its panel, so only adult entries can
# replace the raw pUC19 estimates in this sensitivity analysis.
puc <- data.table::fread(puc_path,data.table=FALSE,na.strings="NA") %>%
  filter(release=="current",filter=="exclude_junctions")
stopifnot(setequal(puc$sample_id,p$sample_id[p$stage=="adult"]))
filtered <- reparse_decimal(data.frame(mc=100*puc$mc/puc$denominator,hmc=100*puc$hmc/puc$denominator))
i <- match(p$sample_id,puc$sample_id)
p$Ufiltered_to_M <- .01*filtered$mc[i]
p$Ufiltered_to_H <- .01*filtered$hmc[i]

# 3. Confirm each adult lambda denominator before adding positions.
# Leave unresolved modified reads out of both measured fractions.
adult_root <- file.path(repos,unique(library_key$pipeline_source[library_key$stage=="adult"]))
sources <- c(unname(definitions),normalizePath(puc_path))
direct <- list()
for (id in puc$sample_id) {
  counts <- list()
  for (mark in c("mc","hmc","modc")) {
    path <- one(file.path(adult_root,"controls/modc_quantification",paste0(id,".*.CG.",mark,"_bismark.bed.gz")))
    sources <- c(sources,path)
    x <- data.table::fread(path,header=FALSE,data.table=FALSE)
    lambda <- "Enterobacteriophage_lambda_NCBI_1993-04-28.genome"
    stopifnot(setequal(x$V1,c("pUC19",lambda)))
    x <- filter(x,V1==lambda)
    stopifnot(!anyDuplicated(x$V2),all(x$V3==x$V2+1L))
    denominator <- data.frame(pos=x$V2,n=x$V5+x$V6)
    if (mark=="mc") reference <- denominator else stopifnot(identical(reference,denominator))
    counts[[mark]] <- x$V5
  }
  stopifnot(all(counts$modc>=counts$mc+counts$hmc),all(counts$modc<=reference$n))
  total <- sum(reference$n)
  fraction <- vapply(counts,sum,0)/total
  direct[[id]] <- data.frame(sample_id=id,Mraw_to_M=fraction["mc"],Mraw_to_H=fraction["hmc"],
    Mraw_to_unknown=fraction["modc"]-fraction["mc"]-fraction["hmc"],lambda_reads=total,row.names=NULL)
}
rates <- left_join(p,bind_rows(direct),by="sample_id",relationship="one-to-one")
print(rates[c("sample_id","U_to_M","Ufiltered_to_M","M_to_M","Mraw_to_M","H_to_H")])
files <- data.frame(file=sources,digest=unname(vapply(sources,function(f) digest::digest(file=f,algo="sha256"),"")))
write_precise(files,file.path(tables,"calibration_inputs.tsv"))
write_precise(rates,file.path(tables,"calibration_rates.tsv"))
saveRDS(rates,file.path(tables,"calibration_rates.rds"))
cat("Control error inputs for",nrow(p),"libraries saved in",tables,"\n")
