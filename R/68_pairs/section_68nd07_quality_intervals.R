# 68_pairs/section_68nd07_quality_intervals.R
# How much does the exact context match alter the high-minus-low contrast?
# Unit: a measured rate, a gap or a sequence slope, with the mice held fixed.
# Inputs: 68nd06 rematched chromosome omissions.
# Outputs: tables/quality.tsv, historical/quality_first_report.tsv and support_intervals.tsv.
# Working directory: research/R
# Rscript 68_pairs/section_68nd07_quality_intervals.R

suppressPackageStartupMessages(library(dplyr))
source("68_pairs/balanced_backgrounds.R")
hist <- "68_pairs/historical"
dir.create(hist,showWarnings=FALSE)
raw <- data.table::fread(file.path(pair_tables,"quality_omissions.tsv.gz"),na.strings="NA",data.table=FALSE)
metrics <- setdiff(names(raw),c("sample","background","omit"))
order <- c("all",autosomes)

# 1. Subtract only the numerical measurements. The first historical
# attempt subtracted a text background label and halted here.
both <- raw %>% filter(sample %in% mouse_ids) %>% group_by(omit,background) %>%
        summarise(across(all_of(metrics),mean),.groups="drop") %>% mutate(sample="mice")
combined <- bind_rows(raw,both)
rows <- list()
for (id in c(mouse_ids,"mice","reference")) {
  subset <- combined[combined$sample==id,]
  groups <- split(subset,subset$background)
  series <- lapply(groups,function(x) {
    y <- as.matrix(x[match(order,x$omit),metrics])
    y <- y[,colSums(!is.na(y))>0,drop=FALSE]
    stopifnot(nrow(y)==20L,!anyNA(y))
    y
  })
  series$matched_difference <- series$matched_highH-series$matched_lowH
  for (name in names(series)) {
    q <- genomic_interval(series[[name]])
    rows[[length(rows)+1L]] <- data.frame(sample=id,background=name,metric=q$measure,q[c("value","lo","hi")])
  }
}
report <- bind_rows(rows)
write_precise(report,file.path(hist,"quality_first_report.tsv"))

# 2. The support counts describe the observed data. The earlier
# report also attached jackknife intervals to n, words and strong
# sites. Remove those intervals while retaining the counts themselves.
support <- report$metric %in% c("motifs","n") | endsWith(report$metric,"_n")
write_precise(report[support,],file.path(hist,"support_intervals.tsv"))
report[support,c("lo","hi")] <- NA_real_
print(filter(report,sample=="mice",metric %in% c("mean_H","TM_slope_H","TM_slope_T","TM_slope_fail")))
write_precise(report,file.path(pair_tables,"quality.tsv"))
cat("Saved",nrow(report),"results with",sum(support),"exact count rows in",pair_tables,"\n")
