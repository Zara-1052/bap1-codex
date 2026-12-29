# 16_external_rna/section_16v_continuous_genes.R
# Which long genes can link each external RNA response to both ages of Bap1 chromatin?
# Unit    The same M10 gene in a laboratory assay and external RNA comparison
# Inputs  19e lab100 effects, 16u pooled responses, 16h control levels,
#         16k individual-library fits and 14b verified gene lists
# Outputs 16_external_rna/tables/continuous_chromatin_{population,common,eligibility}*
# From research/R in cleave run   Rscript 16_external_rna/section_16v_continuous_genes.R

suppressPackageStartupMessages(library(dplyr))
source("16_external_rna/public_models.R")
source("16_external_rna/continuous_design.R")
out <- "16_external_rna/tables"
read_table <- function(path) data.table::fread(path,nThread = 1,data.table = FALSE,na.strings = c("","NA"))
parent <- read_table("19_long_genes/tables/lab100_genes.tsv.gz")
pooled <- read_table(file.path(out,"coverage_cross_assay_common.tsv.gz"))
authors <- read_table("14_perturbations/tables/published_gene_sets_verified.tsv")
keys <- c("gid","chrom","start","end")
limits <- c(start_columns[1:3],"normalTRAP_baseline")
panels_for_fit <- c("brd4","etv1","top1_2b","etv1","top1_2b")
measures <- c(rep("exon",3),rep("body",2))

# 16v.1  Require stable IDs and exact coordinates
# The long-gene comparison uses the original annotations with disputed
# transcript parents removed. Preserve an audit before restricting coverage.
baseline <- filter(parent,main)
released <- select(pooled,all_of(c(keys,effect_columns,limits,"normalTRAP_exon")))
joined <- inner_join(baseline,released,by = keys,relationship = "one-to-one")
unmatched <- anti_join(baseline,released,by = keys)
if (nrow(unmatched)) print(head(select(unmatched,all_of(keys))))
stopifnot(nrow(joined) == sum(baseline$gid %in% pooled$gid))
for (name in c("etv1","top1")) {
  file <- if (name == "etv1") "coverage_etv1_vs_ctrl_1.tsv.gz" else "coverage_top1_2b_vs_ctrl_2.tsv.gz"
  values <- read_table(file.path(out,file))
  stopifnot(!anyDuplicated(values$gene_id_unversioned))
  joined[[paste0(name,"_ctrl_body")]] <- values$ctrl_full_body[match(joined$gid,values$gene_id_unversioned)]
}
print(select(filter(joined,name %in% c("Mef2c","Rbfox1","Wwox")),gid,name,brd4_exon,etv1_exon,adult_share_diff))

# 16v.2  Build the earlier pooled analysis and the count-based follow-up
# In the latter retain the pooled estimates on exactly the same genes. All
# external treatment effects are knockdown minus control in log2 units.
for (raw in c(FALSE,TRUE)) {
  data <- joined
  if (raw) for (i in seq_along(effect_columns)) {
    response <- effect_columns[i]
    control <- start_columns[i]
    fit <- public_matrix(measures[i],panels_for_fit[i]) %>% select(gid,logFC,control_CPM)
    names(fit)[2:3] <- c(response,control)
    names(data)[match(c(response,control),names(data))] <- paste0(c(response,control),"_pooled")
    data <- left_join(data,fit,by = "gid",relationship = "one-to-one")
  }
  starts <- c(brd4 = start_columns[1],etv1 = start_columns[2],top1 = start_columns[3],
              normalTRAP = "normalTRAP_baseline",etv1_body = start_columns[4],top1_body = start_columns[5])
  for (label in names(starts)) data[[paste0(label,"_start")]] <- log2(data[[starts[[label]]]]+1)
  data$density_log <- log2(data$density+1)
  data$selected <- data$gid %in% authors$gid
  changes <- unlist(lapply(c("early","adult"),function(age) paste(age,outcomes,"diff",sep = "_")))
  required <- c(context,effect_columns,"adult_RNA","p12_RNA",changes)
  minimum <- limits
  if (raw) {
    required <- c(required,paste0(effect_columns,"_pooled"))
    minimum <- c(minimum,start_columns[4:5],paste0(start_columns[1:3],"_pooled"))
  }
  enough <- rowSums(data[minimum] >= 1,na.rm = TRUE) == length(minimum)
  complete <- Reduce("&",lapply(data[required],is.finite))
  audit <- data.frame(data[keys],enough,complete,selected = data$selected,included = enough & complete)
  counts <- data.frame(population = c("parent_main","coordinate_join","external_signal_ge1","complete","outside_selected"),
            n = c(nrow(baseline),nrow(data),sum(enough),sum(enough & complete),sum(enough & complete & !data$selected)))
  selected <- data[enough & complete, ]
  stopifnot(!anyDuplicated(selected$gid),n_distinct(selected$chrom) == 19L)
  print(counts)
  suffix <- if (raw) "_raw" else ""
  save <- function(x,field,large = TRUE) {
    file <- file.path(out,paste0("continuous_chromatin_",field,suffix,if (large) ".tsv.gz" else ".tsv"))
    readr::write_tsv(x,file,na = "",num_threads = 1)
    cat(file,nrow(x),"rows\n")
  }
  save(selected,"common")
  # The first pooled export retained the transformed body controls only.
  # Keep this earlier schema beside the later regression-check version.
  if (!raw) save(select(selected,-etv1_ctrl_body,-top1_ctrl_body),"common_first_export")
  save(audit,"eligibility")
  save(counts,"population",FALSE)
}
