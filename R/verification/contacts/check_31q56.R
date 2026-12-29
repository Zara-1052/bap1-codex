# Independent readback of every original and rebuilt Excel cell.
# Compare the five highlighted estimates before checking the rendering.
source("verification/contacts/compare.R")
folder <- "31_panels/historical/staging"
data <- fread(file.path(folder,"workbook.tsv"),na.strings="NA")
placement <- fread(file.path(folder,"placement.tsv"))
book <- "Hi-C-comparisons.xlsx"
tests <- list()
for (label in c("original","new")) {
  file <- file.path(if (label=="original") "../paper" else folder,book)
  stopifnot(!any(grepl("externalLinks",unzip(file,list=TRUE)$Name)))
  for (sheet in c("1C","2E","S1F","Placement")) {
    x <- if (sheet=="Placement") placement else data[panel==sheet]
    if (sheet %in% c("1C","S1F")) x <- x[,1:22,with=FALSE]
    y <- as.data.table(readxl::read_excel(file,sheet=sheet))
    stopifnot(ncol(x)==ncol(y))
    headers <- names(y)
    if (label=="new")
      stopifnot(identical(headers,names(readxl::read_excel(file.path("../paper",book),sheet=sheet,n_max=0))))
    setnames(y,names(x))
    id <- paste(label,sheet)
    # Decimal display quantities copied from rounded archival tables
    # retain the same margin used for 31k. Sizes and order stay exact.
    tests[[id]] <- check_columns(x,y,id,tolerance=1e-12,relative=5.01e-12,
        exact=c("n","hits","other_hits","others","archived_n_query","archived_observed","finest_hits",
                "finest_n","finest_other_hits","finest_others","archived_n","supported_n","supported_hits"))
  }
}
note <- readLines("../paper/Hi-C-review.md")
plain <- chartr("−","-",gsub("[*]","",note))
counts <- fread(file.path(folder,"review_counts.tsv"))
metrics <- setNames(counts$value,counts$metric)
examples <- fread(file.path(folder,"review_examples.tsv"))
number <- function(v) format(v,trim=TRUE,big.mark=",",scientific=FALSE)
for (i in seq_len(nrow(examples))) {
  row <- examples[i]
  sep <- if (row$definition=="finest") " / " else "/"
  texts <- c(paste(number(row$hits),number(row$n),sep=sep),
             paste(number(row$other_hits),number(row$others),sep=sep),
             if (row$panel=="1C") sprintf("%+.3f",row$estimate) else sprintf("%+.2f",row$estimate),
             sprintf("[%.2f, %.2f]",row$low,row$high))
  located <- Reduce("&",lapply(texts,function(s) grepl(s,plain,fixed=TRUE)))
  if (sum(located)!=1L) {print(texts);stop("Undocumented report row")}
}
for (key in c("pool","trials","placed","inside","common_sites","common_hits","exact_loop_parents","loop_queries",
              "unmatched_atac","unmatched_ub","adult_a","adult_b","raw_sums","uncapped_n","pooled","acetylated"))
  stopifnot(any(grepl(number(round(metrics[[key]])),note,fixed=TRUE)))
stopifnot(any(grepl(sprintf("%.2f",metrics[["maximum_se"]]),note,fixed=TRUE)),
          metrics[["first_pink"]]==2,metrics[["second_pink"]]==4,metrics[["september_pink"]]==8,
          metrics[["september_matches"]]==42,metrics[["uncapped_signs"]]==0,
          any(grepl(sprintf("%d of 24 cells",metrics[["wrong_sign"]]),note,fixed=TRUE)))
calls <- fread(file.path(folder,"review_calls.tsv"))
for (i in 1:nrow(calls)) stopifnot(any(grepl(paste0(number(calls$calls[i]),"/",number(calls$n[i])),note,fixed=TRUE)))
write_comparisons(tests,"31q56.tsv")
