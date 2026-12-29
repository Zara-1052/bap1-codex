# 54_biochemical_review/section_54b03_purified_tet3.R
# Do faster substrates in the mTET3 workbook also lose protection more rapidly in cells?
# Unit    One assay column, then a six-base word that may occur more than once.
# Inputs  Retained tet3.xlsx, the 54b01 manifest, the 54e01 slopes and the 54e03 endpoint rates.
# Outputs tables/substrates.tsv, time_points.tsv, activity.tsv, activity_agreement.tsv and cell_agreement.tsv.
# From research/R in mariner_env run
# Rscript 54_biochemical_review/section_54b03_purified_tet3.R

suppressPackageStartupMessages(library(dplyr))
source("54_enzyme_controls/enzyme_inputs.R")
tables <- "54_biochemical_review/tables"
path <- file.path(source_data,"tet/tet3.xlsx")
manifest <- read.delim(file.path(tables,"tet_files.tsv"))
stopifnot(sha(path)==manifest$sha256[manifest$stored_as=="tet3.xlsx"])
slopes <- readRDS(file.path(enzyme_tables,"source_rates.rds"))
comparisons <- c("non_CGI_84","non_CGI_72","non_CGI_Dec")

# 1. In sheet "all", rows 34 to 27 read from 5' to 3'. The analyzed
# C is row 31. Include a column only with eight bases and a G in row 30.
block <- function(range,type="text") {
  as.matrix(readxl::read_excel(path,sheet="all",range=range,col_names=FALSE,
                               col_types=type,.name_repair="minimal"))
}
bases <- block("A24:IY34")
stopifnot(bases[31-23,3]=="Analyzed C", block("D88:D88")[1,1]=="average slope")
columns <- 5:259
seq8 <- t(bases[34:27-23,columns])
stopifnot(all(seq8[,4]=="C"))
complete <- rowSums(is.na(seq8))==0
reason <- case_when(
  is.na(seq8[,5]) ~ "missing base after C",
  !complete ~ "incomplete outer flank",
  seq8[,5]!="G" ~ "known non-CG",
  TRUE ~ "complete CG")
word <- function(x) paste0(ifelse(is.na(x),".",x),collapse="")
substrates <- data.frame(column=columns, construct=bases[1,columns],
    CpN=as.integer(bases[3,columns]), octamer=apply(seq8,1,word),
    partner=seq8[,5], complete, reason)
substrates$hexamer <- ifelse(reason=="complete CG",substr(substrates$octamer,2,7),NA_character_)
# The revised review called both incomplete records non-CG. The last
# column has no observed next base. Both remain outside the comparison.
substrates$review_label <- ifelse(!complete,"incomplete non-CG",reason)
print(table(substrates$reason))
print(subset(substrates,!complete))
if (!identical(columns[!complete],258:259) || any(seq8[!complete,5]=="G",na.rm=TRUE))
  stop("Re-examine the incomplete flanks")

# 2. Reconstruct the two slopes, including the blanks left out of the
# deposited fit. Missing times in the fit do have assay measurements.
# Never impute an unobserved time from the fitted line.
time_rows <- c(39:44,47:52)
fit_rows <- c(69:74,76:81)
x <- block("D39:IY81","numeric")
measurements <- 1 - x[time_rows-38,-1]
used <- x[fit_rows-38,-1]
minutes <- x[time_rows-38,1]
stopifnot(all(x[fit_rows-38,1]==minutes))
time_points <- data.frame(column=rep(columns,each=12),
              trial=rep(rep(1:2,each=6),length(columns)),
              minute=rep(minutes,length(columns)),sheet_row=rep(time_rows,length(columns)),
              fraction_converted=c(measurements),included=!is.na(c(used)),fit_value=c(used))
# Center both quantities within the retained trial and substrate.
one_slope <- function(i) {
  d <- time_points[time_points$column==i & time_points$included,]
  vapply(1:2,function(trial) {
    t <- d$minute[d$trial==trial]
    y <- d$fraction_converted[d$trial==trial]
    if (length(t)<2 || anyNA(y)) stop("Cannot fit column ",i," trial ",trial)
    sum((t-mean(t))*(y-mean(y)))/sum((t-mean(t))^2)
  },numeric(1))
}
estimate <- vapply(columns,one_slope,numeric(2))
substrates$trial1 <- estimate[1,]
substrates$trial2 <- estimate[2,]
substrates$fitted_average <- colMeans(estimate)
stored <- block("E83:IY88","numeric")
substrates$sheet_trial1 <- stored[1,]
substrates$sheet_trial2 <- stored[4,]
substrates$activity <- stored[6,]            # mean fraction converted per minute
cat(sum(!time_points$included),"of",nrow(time_points),"times omitted in the workbook fits\n")
print(subset(time_points,column==5))
print(substrates[1,])

# 3. The source compares the workbook mean with the signed cellular
# slope. Keep the sign when computing r. The historical report uses r².
assay <- substrates %>% filter(reason=="complete CG") %>%
  select(column,construct,CpN,hexamer,activity) %>% mutate(log2activity=log2(activity))
stopifnot(all(assay$activity>0),all(assay$hexamer %in% rownames(slopes)))
print(assay[c(which.max(assay$activity),which.min(assay$activity)),])
print(assay %>% count(hexamer) %>% filter(n>1))
site_rates <- assay %>% mutate(unit="all_sites",measurements=1L)
word_rates <- function(f,label) {
  assay %>% group_by(hexamer) %>%
    summarise(measurements=n(),activity=f(activity),log2activity=f(log2activity),.groups="drop") %>%
    mutate(unit=label)
}
activity <- bind_rows(site_rates,word_rates(mean,"hexamer_mean"),word_rates(median,"hexamer_median"))
activity <- cbind(activity,slopes[match(activity$hexamer,rownames(slopes)),comparisons])
stopifnot(!anyNA(activity[comparisons]))
# A mean of logs and a log of means weight repeat measurements differently.
agreement <- bind_rows(lapply(comparisons,function(key) {
  activity %>% group_by(unit) %>% summarise(
    column=key,n=n(),words=n_distinct(hexamer),
    log_after_r=cor(.data[[key]],log2(activity)),log_before_r=cor(.data[[key]],log2activity),
    log_after_r2=log_after_r^2,log_before_r2=log_before_r^2,.groups="drop")
}))
print(agreement)

# 4. Compare TET3 induction with decitabine on the full set of deposited
# words, then compare the two assay readouts with and without islands.
cell <- data.frame(comparison="induction vs decitabine",scope="deposited non-CGI",
                   n=nrow(slopes),r=cor(slopes$non_CGI_84,slopes$non_CGI_Dec))
for (mask in c("all","expanded_nonCGI")) {
  rates <- read_control(paste0("rates/",mask,".tsv"))
  cell <- rbind(cell, data.frame(comparison="WGBS vs ACE",scope=mask,n=nrow(rates),
          r=cor(rates$WGBS_pp_per_h,rates$ACE_pp_per_h)))
}
cell$r2 <- cell$r^2
print(cell)
write_precise(substrates,file.path(tables,"substrates.tsv"))
write_precise(time_points,file.path(tables,"time_points.tsv"))
write_precise(activity,file.path(tables,"activity.tsv"))
write_precise(agreement,file.path(tables,"activity_agreement.tsv"))
write_precise(cell,file.path(tables,"cell_agreement.tsv"))
cat(nrow(assay),"assays for",n_distinct(assay$hexamer),"words. Saved tables in",tables,"\n")
