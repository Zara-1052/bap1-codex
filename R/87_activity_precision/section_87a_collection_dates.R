# 87_activity_precision/section_87a_collection_dates.R
# How much chromatin and RNA information recurs across independent dates?
# Unit: one 25 kb bin and an observed genotype pair within a collection date.
# Inputs: 80e and 80f grid, 81e assay roster, 34b normalized nuclear RNA,
#         10 sample biology. Outputs: 87_activity_precision/measurements/
#         grid.rds and tables/{libraries,RNA_pairs,dates,neighbors}.tsv
# Working directory: research/R
# Rscript 87_activity_precision/section_87a_collection_dates.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_precision/date_measurements.R")
source("shared/decimal_input.R")
dir.create(activity_tables,recursive=TRUE,showWarnings=FALSE)
dir.create(activity_inputs,recursive=TRUE,showWarnings=FALSE)
metadata <- activity_libraries()
grid <- readRDS(file.path(discord_tables,"grid_counts.rds"))
panel <- regional_data()
libraries <- read.delim("10_rna/tables/public_rnaseq_biology.tsv")
rna <- tsv_decimal("34_regional/tables/rna_bin_logcpm.tsv.gz")
data.table::setDTthreads(1L)
keys <- c("chrom","start")

# 1. Construct one genotype contrast per collection day. Keep four
# ubiquitin dates, three acetylation dates and two ATAC dates in
# adults. Each mark measured at P12 has two collections.
stopifnot(all(metadata$lib>0),all(metadata$kind=="count"),!anyDuplicated(metadata$name))
roster <- metadata %>% count(arm,label,collection,gt)
print(roster)
print(count(distinct(roster,arm,collection),arm))
write_precise(metadata[c("name","label","arm","collection","gt","lib")],file.path(activity_tables,"libraries.tsv"))
positions <- left_join(panel[keys],grid,by=keys,relationship="one-to-one")
stopifnot(!anyNA(positions),identical(positions$start,panel$start))
blocks <- read_chromatin(positions,metadata)
print(head(blocks[[1]]$values))
for (arm in names(primary_assays)) {
  label <- primary_assays[[arm]]
  selected <- Filter(function(x) x$label==label,blocks)
  average <- Reduce("+",lapply(selected,"[[","values"))/length(selected)
  stopifnot(max(abs(average[,2]-average[,1]-panel[[paste0(arm,"_raw")]]))<1e-9,
            max(abs(rowMeans(average)-panel[[paste0(arm,"_level")]]))<1e-9)
}

# 2. Keep the seven matched RNA pairs initially. Verify sex, age,
# date and order before deciding whether to average them by day.
stopifnot(all(panel[keys]==rna[keys]),!anyDuplicated(libraries$public_name))
pairs <- list()
for (j in 1:7) {
  ids <- paste0("RNAseqLate",c("Ctrl","Mut"),j)
  m <- libraries[match(ids,libraries$public_name), ]
  stopifnot(identical(m$condition,c("ctrl","mut")),all(m$stage=="adult"),
            nrow(unique(m[c("sex","age_days","collection_date")]))==1L)
  b <- joint_cell("R",m$collection_date[1],j,as.matrix(rna[ids]))
  blocks[[block_id(b)]] <- b
  pairs[[j]] <- data.frame(pair=j,m[c("public_name","condition","sex","age_days","collection_date")])
}
pair_key <- bind_rows(pairs)
stopifnot(n_distinct(pair_key$collection_date)==2L)
print(pair_key)
write_precise(pair_key,file.path(activity_tables,"RNA_pairs.tsv"))
expression <- Filter(function(x) x$label=="R",blocks)
means <- Reduce("+",lapply(expression,"[[","values"))/length(expression)
stopifnot(max(abs(means[,2]-means[,1]-panel$cov_change))<1e-7)

# 3. Build the neighboring activity panel only after applying the
# original eligibility restriction. A bin can have at most eight
# neighbors within 100 kb, including the two at distance exactly 100 kb.
good <- panel$valid
d <- model_input()
blocks <- subset_blocks(blocks,good)
stopifnot(all(d[keys]==panel[good,keys]))
nearby <- Filter(function(b) b$label %in% c("A","O","R","a"),blocks)
y <- do.call(cbind,lapply(nearby,"[[","values"))
neighbor <- neighborhood(y,d)
d$neighbors <- neighbor$count
for (j in seq_along(nearby)) {
  a <- nearby[[j]]
  b <- joint_cell(paste0("nb",a$label),a$day,a$pair,neighbor$values[,2L*j-c(1L,0L)])
  blocks[[block_id(b)]] <- b
}
labels <- count(d,neighbors)
print(labels)
write_precise(labels,file.path(activity_tables,"neighbors.tsv"))
daily <- date_design(blocks)
print(daily$key)
write_precise(daily$key,file.path(activity_tables,"dates.tsv"))

# 4. Preserve the outcome units. f is the change in the 5hmCG
# percentage of the typed sum, while CAC and CC measure protection
# in the two deep EM-seq tracks. Adjustments are selected in 87g.
outcomes <- transmute(d,T=adult_T,f=adult_share,CAC=all_CAC_diff,CC=all_CC_diff,
                      batch1=adult_T_1,batch2=adult_T_2)
fields <- c("chrom","start","mb","neighbors","cov_count","log_nref","fraction_covered","log_genes_bp",
     "log_islands_bp","log_ntss","gc_frac","cac_number","cac_coverage","cc_number","P13_meanpc",
     "P13_change","adult_meanpc","adult_change","adult_k36me2_meanrank","adult_k36me2_response",
     "P12_k27_raw","P12_k27_level","adult_k27_raw","adult_k27_level","adult_k4_raw","adult_k4_level",
     "adult_z_meanrank","adult_z_response","adult_ring_raw","adult_ring_level","p12_exp","p12_delta",
     "all_CAC_diff",paste0(rep(c("adult_T","adult_H","P12_T","P12_H"),each=2),"_ctrl",1:2))
atac <- filter(metadata,arm=="adult_atac")
individual <- log_measurements(positions[good, ],atac)
saveRDS(list(sites=d[fields],blocks=blocks,outcomes=outcomes,atac=individual),
        file.path(activity_inputs,"grid.rds"))
cat(nrow(d),"usable bins and",ncol(daily$matrix),"dated columns in",activity_inputs,"\n")
