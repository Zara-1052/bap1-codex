# Rscript verification/rna/check_64_artifacts.R after 64b and isolated replay
source("verification/rna/atac_checks.R")
source("64_atac/peak_intervals.R")
logs <- function(name) trimws(readLines(file.path(study64,"verify/logs",paste0(name,".log"))))
replay <- "verification/rna/iterations/64_provenance"
checks <- list()
checks$identity <- compare64("artifact_crosswalk.tsv",audit64,atol=0,rtol=0)
first <- readLines(file.path(study64,"logs/provenance.log"))
start <- grep(" artifacts$",first)[1L]
old <- read.table(text=first[start+2:13],header=FALSE,stringsAsFactors=FALSE)[-1L]
x <- read64("shifted_crosswalk.tsv")
names(old) <- names(x)
checks$first <- compare_sheet(x,old,"original shifted-key comparison",atol=0,rtol=0)
v1 <- logs("v1_tables")
v1b <- logs("v1b_summit_widths")
x <- read64("shift_test.tsv")
lines <- with(x,sprintf("shift %+d: BED up identical to full-peak up summit windows %d/7620; down %d/3744",
                        shift,up,down))
checks$shift <- compare_sheet(data.frame(line=lines),data.frame(line=grep("^shift",v1,value=TRUE)),
                              "move both ends of appended summit")
a <- read64("summit_proximity.tsv")
stopifnot(sprintf("BED up windows with a full-peak summit window start within 1 bp (any row): %d / %d",
       sum(a$near),nrow(a)) %in% v1)
b <- read64("summit_sheets.tsv")
checks$sheets <- compare_sheet(data.frame(line=paste("summit sheet",b$sheet,"rows",b$rows)),
    data.frame(line=grep("^summit sheet",v1,value=TRUE)),"other summit sheets")
w <- read64("summit_widths.tsv")
numbers <- as.numeric(sub("^[^ ]+ +","",v1b[2:9]))
checks$widths <- compare_sheet(data.frame(value=round(unlist(w[1:8],use.names=FALSE),6)),
                               data.frame(value=numbers),"summit width distribution",atol=0,rtol=0)
stopifnot(sprintf("width==401: %d of %d",w$ordinary,w$rows) %in% v1b,
          sprintf("non-401 n %d sig %d",w$merged,w$selected) %in% v1b)
d <- read64("artifact_membership.tsv.gz")
for (path in unique(d$artifact)) {
  matrix <- endsWith(path,".gz")
  input <- if (matrix) gzfile(path,"rt") else file(path,"rt")
  if (matrix) readLines(input,n=1L)
  chunks <- list()
  repeat {
    rows <- readLines(input,n=100L)
    if (!length(rows)) break
    chunks[[length(chunks)+1L]] <- sub("^([^\t]*\t[^\t]*\t[^\t]*).*","\\1",rows,perl=TRUE)
  }
  close(input)
  coordinates <- read.delim(text=unlist(chunks),header=FALSE,col.names=bed_fields)
  observed <- d[d$artifact==path,]
  checks[[path]] <- compare_sheet(observed[bed_fields],coordinates,path,atol=0,rtol=0)
  if (matrix) {
    n <- length(unique(bed_key(observed)))
    direction <- if (grepl("_up[.]",basename(path))) "summit_up" else "summit_down"
    stopifnot(all(observed[[direction]]),
      sprintf("%s: rows=%d group_boundaries=[0, %d] identical_to_BED=True overlap=%d",
                 basename(path),nrow(observed),nrow(observed),n) %in% v1)
  }
}
p <- read64("plot_titles.tsv")
stopifnot(all(p$md5==unname(tools::md5sum(p$file))),all(p$displayed==p$summit_count),
          all(p$displayed!=p$full_count))
tags <- read64("annotations.tsv.gz")
for (name in c("fullpeak","summit")) {
  x <- tags[tags$run==name,]
  y <- read64(paste0(name,".tsv.gz"),replay)
  y$interval <- paste0(y[[1]],":",y[[2]],"-",y[[3]])
  y$label <- y$cls
  y$group <- y$grp
  fields <- c("interval","annotation","label","group")
  checks[[name]] <- compare_sheet(x[fields],y[fields],paste(name,"per-region annotations"))
}
for (name in c("s6d_annotation_shares.tsv","s6d_tests.tsv")) {
  x <- read64(name)
  y <- read64(name,audit64)
  y$run <- sub(" .*","",y$run)
  for (col in intersect(names(x),c("pct","pct_group","pct_not_sig"))) x[[col]] <- round(x[[col]],2L)
  if ("odds_ratio" %in% names(x)) {
    x$odds_ratio <- round(x$odds_ratio,3L)
    checks$tails <- compare_sheet(x["fisher_p"],y["fisher_p"],"Fisher probabilities",atol=0,rtol=1e-8)
    y$fisher_p <- NULL
  }
  checks[[name]] <- compare_sheet(x[names(y)],y,name,atol=0,rtol=0)
}
x <- read64("alternate_annotation.tsv")
for (g in c("up","down","ns")) {
  old <- grep(paste0("^",g," +[0-9]"),v1,value=TRUE)
  y <- t(vapply(strsplit(old," +"),function(a) as.numeric(a[-1]),numeric(6L)))
  d <- x[x$group==g,]
  checks[[g]] <- compare_sheet(data.frame(count=d$count,percentage=round(d$percentage,2)),
     data.frame(count=y[1,],percentage=y[2,]),paste("review grouping",g),atol=0,rtol=0)
}
r <- read64("annotation_references.tsv")
control <- ifelse(r$reference=="not significant","ns",r$reference)
group <- ifelse(r$classes=="Promoter","Promoter","['Intron', 'Distal']")
line <- sprintf("%s vs %s %s: %s=%.4f vs %s=%.4f; OR=%.3f p=%.3g",r$group,control,group,
              r$in_group,r$pct_group/100,r$in_reference,r$pct_reference/100,r$odds_ratio,r$fisher_p)
checks$controls <- compare_sheet(data.frame(line=sort(line)),
     data.frame(line=sort(grep(" vs (ns|down) ",v1,value=TRUE))),"reference group alternatives")
write_checks(do.call(rbind,checks),"verification/rna/64_artifacts.tsv")
