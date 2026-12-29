# 65_gst_runs/section_65ga06_export_scale.R
# Can one recover integer counts and the original sample identities without a fit?
# Unit    One column of normalized counts in each of three DiffBind exports.
# Inputs  65ga01 labels, 65ga03 recovered counts, full laboratory CSVs.
# Outputs 65_gst_runs/tables/ export_columns.tsv, age_samples.tsv,
#         initial_scale_failures.tsv and aug_filter_limits.tsv.
# From research/R in mariner_env run   Rscript 65_gst_runs/section_65ga06_export_scale.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_runs/input_tables.R")
lib <- gst_libraries()
factors <- read_gst("normalized_factors.tsv")
pd <- reticulate::import("pandas",convert=FALSE)

# 1. These names are a hypothesis for the independent read test in
# 65ga07. Adult replicate 6 was sequenced in April with the P12
# libraries. The adult P90 pair carry other column labels in August.
library_name <- function(column,version) {
  genotype <- ifelse(grepl("mut",column),"mut","ctrl")
  id <- as.integer(sub(".*([0-9])$","\\1",column))
  if (version=="aug") {
    number <- as.integer(sub("S([0-9]+).*","\\1",column))
    group <- ifelse(number>10L,"a250724","a250917")
  } else {
    group <- case_when(startsWith(column,"P90") ~ "a250724",
                       startsWith(column,"P12") ~ "P12",
                       startsWith(column,"P13") ~ "P13",
                       id==6L ~ "a260404",TRUE ~ "a250917")
    id[group=="a260404"] <- 1L
  }
  paste0(group,"_",genotype,id)
}
print(library_name(c("P90ctrl1","adult_ctrl6","P12_ctrl1","P13_ctrl1"),"agectrl"))

# 2. The first age calculation tried mean mapped depth divided by
# library depth. The first August calculation used the minimum
# observed positive value as one count. Test the integer requirement
# explicitly, then use the recovered multiplier for every column.
sheets <- attempts <- list()
for (version in c("aug","agectrl","agemut")) {
  rec <- read_gst(paste0("raw_",version,".rds"))
  names <- colnames(rec$raw)
  match_id <- match(library_name(names,version),lib$lib)
  stopifnot(!anyNA(match_id),!anyDuplicated(match_id))
  d <- lib[match_id,]
  k <- factors[factors$table==version,]
  stopifnot(identical(k$column,names))
  # The reviewer used the default pandas decimal reader. It is used
  # here only to decode the CSV, so last-bit rank ties are repeatable.
  measured <- reticulate::py_to_r(pd$read_csv(table_file(version,TRUE),index_col=0L))
  unmatched <- which(peak_key(measured)!=peak_key(rec$interval))
  if (length(unmatched)) {
    print(cbind(measured[head(unmatched),key],rec$interval[head(unmatched),key]))
    stop("Export order differs for ",version)
  }
  stopifnot(nrow(measured)==nrow(rec$interval))
  y <- as.matrix(measured[names])
  minimum <- apply(y,2,function(x) min(x[x>0]))
  spacing <- apply(y,2,function(x) min(diff(sort(unique(c(x,0))))))
  observed <- minimum/k$k
  expected <- mean(d$bam_mapped)/d$bam_mapped
  for (rule in c("mapped","minimum","spacing","integer")) {
    multiplier <- switch(rule,mapped=expected,minimum=minimum,spacing=spacing,integer=observed)
    scaled <- sweep(y,2,multiplier,"/")
    deviation <- abs(scaled-round(scaled))
    attempts[[paste(version,rule)]] <- data.frame(version,rule,column=names,multiplier,
       max_deviation=apply(deviation,2,max),not_integral=colSums(deviation>=1e-6),
       different_cells=colSums(round(scaled)!=rec$raw))
    if (rule=="integer") stopifnot(max(deviation)<1e-6,all(round(scaled)==rec$raw))
  }
  # The product is constant only if mapped ends are the scale used.
  # Compare this with the quality-filtered full denominator in 65ga07.
  sheets[[version]] <- data.frame(table=version,column=names,track=d$track,bam=d$short,
    run=d$batch,age=ifelse(d$stage=="adult","adult","young"),stage=d$age_token,
    genotype=d$genotype,libsize=d$bam_mapped,reads_in_regions=colSums(rec$raw),
    frip=colSums(rec$raw)/d$bam_mapped,diffbind_factor=observed,
    product=d$bam_mapped*observed,size_factor=(1/observed)/mean(1/observed))
}
sheet <- bind_rows(sheets)
failures <- bind_rows(attempts)
print(failures %>% group_by(version,rule) %>% summarise(columns=sum(not_integral>0),
      max_gap=max(max_deviation),different_cells=sum(different_cells),.groups="drop"))
write_precise(failures,file.path(run_tables,"initial_scale_failures.tsv"))
write_precise(sheet,file.path(run_tables,"export_columns.tsv"))
ages <- sheet %>% filter(table!="aug") %>%
   select(genotype,column,bam,run,age,stage,libsize,reads_in_regions,frip,diffbind_factor)
print(with(ages,table(run,age,genotype)))
write_precise(ages,file.path(run_tables,"age_samples.tsv"))

# 3. What can the retained August table tell us about an undocumented
# count filter? Check the lower tail for several candidate statistics.
# The excluded intervals have no exported count columns.
aug <- read_normalized("aug")
x <- as.matrix(aug[-(1:5)])
limits <- function(name,v) {
  probs <- if(name=="width") c(0,.01,.05,.5) else c(0,.001,.01,.05,.5)
  data.frame(statistic=name,probability=probs,value=quantile(v,probs,names=FALSE))
}
bounds <- bind_rows(limits("max",apply(x,1,max)),limits("mean",rowMeans(x)),
  limits("sum",rowSums(x)),limits("min",apply(x,1,min)),limits("width",aug$width),
  limits("normalized_count_per_kb",1000*rowMeans(x)/aug$width))
print(bounds)
write_precise(bounds,file.path(run_tables,"aug_filter_limits.tsv"))
cat("Saved all 44 identities and recovery tests in",run_tables,"\n")
