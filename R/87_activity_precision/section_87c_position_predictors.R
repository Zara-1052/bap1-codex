# 87_activity_precision/section_87c_position_predictors.R
# Does a signal where DNA is measured add more than the neighboring signals?
# Unit: a control acetylation peak with independent DNA batches for
#       baseline adjustment and testing, evaluated in one of three bands.
# Inputs: 81e individual profiles, 87b controls, outcomes and geometry.
# Outputs: 87_activity_precision/measurements/transfer.rds, tables/
#          transfer_terms.tsv, transfer_tests.tsv and transfer_folds.tsv.gz
# Working directory: research/R
# Rscript 87_activity_precision/section_87c_position_predictors.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_precision/peak_predictors.R")
peaks <- read_activity("peaks")
meta <- activity_libraries(all_assays)
anchors <- peaks$sites
data.table::setDTthreads(1L)

# 1. Recover population-wide library measurements by stable peak
# index. The individual library log uses half a count or 0.05 track
# units. Compare one broad measurement with the central signal.
signals <- list()
for (band in c(band_labels,"full")) {
  q <- panel_marks(band)
  data <- q[match(anchors$ref,q$row), ]
  stopifnot(all(data$row==anchors$ref))
  signals[[band]] <- summarize_marks(data,meta,band)
}
print(head(data.frame(anchors[c("id","width")],full=signals$full$U_full,core=signals$core$U_core)))
fixed <- as.data.frame(lapply(peaks$controls,as.numeric))
x <- bind_cols(anchors[c("ref","chr_n")],fixed,peaks$other_age,bind_cols(signals),peaks$outcomes)
stopifnot(!anyDuplicated(x$ref),!anyDuplicated(names(x)),all(is.finite(as.matrix(x))))
membership <- transmute(anchors,ref,id,chrom,start,end,block=(chr_n-1L)%%5L)
print(count(membership,block))
saveRDS(x,file.path(activity_inputs,"transfer.rds"))
write_precise(membership,file.path(activity_tables,"transfer_folds.tsv.gz"))

# 2. For the first transfer compare the two ways of withholding U.
# 'without U same' leaves flank measurements available. The other
# version leaves the central one. Mark levels stay in both models.
base <- function(held) c(names(fixed),grep(paste0("^[PB]",3L-held,"_"),names(peaks$other_age),value=TRUE))
first <- band_terms("batch1_core","core",base(1))
print(setdiff(first$models$bands,first$models$bands_without_U_same))
print(setdiff(first$models$bands,first$models$bands_without_U_others))

# 3. Specify the same comparison for each position and each batch.
# Neither the held DNA change nor any total or CC outcome enters as
# a predictor. CAC changes are a separate concurrent adjustment.
spec <- tests <- list()
for (held in 1:2) for (band in band_labels) {
  target <- paste0("batch",held,"_",band)
  analysis <- band_terms(target,band,base(held))
  variables <- unique(unlist(analysis$models))
  stopifnot(all(variables %in% names(x)),!target %in% variables,
            !any(grepl("^(batch|T_|CC_)",variables)))
  tests[[target]] <- analysis$tests
  spec[[target]] <- data.frame(target,spec=names(analysis$models),
                  features=vapply(analysis$models,paste,"",collapse=","),row.names=NULL)
}
write_precise(bind_rows(spec),file.path(activity_tables,"transfer_terms.tsv"))
write_precise(bind_rows(tests),file.path(activity_tables,"transfer_tests.tsv"))
cat(nrow(x),"peaks,",nrow(bind_rows(spec)),"predictor sets and",nrow(bind_rows(tests)),
    "contrasts in",activity_tables,"\n")
