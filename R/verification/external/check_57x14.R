# Rscript verification/external/check_57x14.R
# Recover the displayed positions and every mean from both sets of
# per-assignment files. Independent of the omission summary functions.
source("verification/core/compare.R")
source("shared/precision.R")
data.table::setDTthreads(1)
archive <- "../reviews/em_alternatives"
results <- file.path(archive,"results")
current <- "57_alternatives/tables"
figures <- "57_alternatives/figures"
original <- readLines(file.path(archive,"logs/check.log"))
pairs <- c("M1","M2","F1","F2")

# 1. Rebuild point estimates from the two early screens within each
# adult pair. The source passed atol=5e-7 to np.testing.assert_allclose,
# whose default relative term is 1e-7. Report the separate absolute-only
# result as well, including any printed series above that criterion.
recover <- function(stem,folder) {
  x <- read_tsv(file.path(folder,paste0(stem,"_screens.tsv.gz")))
  summary <- read_tsv(file.path(folder,paste0(stem,".tsv")))
  keys <- head(names(summary),match("metric",names(summary))-1L)
  fields <- unique(summary$metric)
  stopifnot(all(fields %in% names(x)),!anyDuplicated(x[c(keys,"pair","screen")]),
            all(substr(x$screen,2,2)!=substr(x$pair,2,2)))
  name <- function(z) do.call(paste,z[keys])
  restored <- sapply(pairs,function(id) {
    selected <- which(x$pair==id)
    key <- name(x)[selected]
    stopifnot(all(table(key)==2))
    b <- rowsum(as.matrix(x[selected,fields]),key)/2
    b[cbind(match(name(summary),rownames(b)),match(summary$metric,colnames(b)))]
  })
  stopifnot(!anyNA(restored))
  value <- rowMeans(restored)
  actual <- cbind(as.matrix(summary[pairs]),value=summary$value)
  direct <- cbind(restored,value=value)
  error <- abs(actual-direct)
  absolute <- which(error>5e-7,arr.ind=TRUE)
  relative <- error>5e-7+1e-7*abs(direct)
  if (nrow(absolute)) {
    all_errors <- data.frame(summary[absolute[,1],c(keys,"metric")],
        field=colnames(actual)[absolute[,2]],published=actual[absolute],computed=direct[absolute],
        difference=error[absolute],failed_original=relative[absolute])
    print(all_errors)
    write_precise(all_errors,paste0("verification/external/57x14_",basename(folder),"_",stem,".tsv"))
  }
  if (any(relative) || (folder==current && nrow(absolute))) stop(stem," ",max(error))
  data.frame(stem,folder,assignments=nrow(x),effects=nrow(summary),max_abs=max(error),
           fail_absolute=nrow(absolute),fail_historical=sum(relative))
}
stems <- sub("_screens.tsv.gz$","",list.files(results,pattern="_screens[.]tsv[.]gz$"))
checks <- do.call(rbind,lapply(stems,function(stem) {
  test <- rbind(recover(stem,results),recover(stem,current))
  stopifnot(any(grepl(paste(stem,test$effects[1],"matches"),original,fixed=TRUE)))
  test
}))
print(checks)
write_precise(checks,"verification/external/57x_recovered.tsv")

# 2. Compare the archived rounded figure inputs. For the fitted line
# allow 1e-9 percentage points after propagating 12-digit input precision.
old <- read_tsv(file.path(results,"local.tsv"))
z <- subset(old,group=="gain" & minimum==3 & separation=="all" & orientation=="other_sex")
points <- read_tsv(file.path(figures,"local_pairs.tsv"))
i <- match(points$metric,z$metric)
j <- match(points$pair,pairs)
ratio <- as.matrix(z[pairs])[cbind(i,j)]
row <- match(points$metric,c("ratio_of_products","neighbor_ratio","gap_ratio"))-1L
offset <- c(.24,.12,-.12,-.24)[j]
stopifnot(nrow(points)==12,!anyDuplicated(points[c("metric","pair")]))
a <- compare_tables(points[c("ratio","ordinate","value","chr_lo","chr_hi")],
   data.frame(ratio,ordinate=row+offset,z[i,c("value","chr_lo","chr_hi")]),"plot A",
   numeric_fields=c("ratio","value","chr_lo","chr_hi"),atol=1e-10)
curve <- compare_tables(file.path(figures,"constant_odds_curve.tsv"),file.path(results,"constant_odds_curve.tsv"),
     "odds curve",numeric_fields="gap_pp",atol=1e-9)
m <- subset(read_tsv(file.path(results,"mixture_examples.tsv")),pair=="average")
state <- read.delim(file.path(figures,"state_points.tsv"))
other <- c(m$low_U,m$high_U,m$ctrl_U,m$mut_U)
gap <- c(m$low_F,m$high_F,m$ctrl_F,m$mut_F)-other
weight <- c(m$mix_prob_low,m$mix_prob_high,NA,NA)
b <- compare_tables(state[c("other","gap","weight")],data.frame(other=100*other,gap=100*gap,weight),
             "mixture",numeric_fields=c("other","gap","weight"),atol=1e-9)
labels <- read_tsv(file.path(figures,"labels.tsv"))
stopifnot(round(labels$theta,3)==1.552,labels$minimum_pairs==33317L,labels$maximum_pairs==35477L,
          labels$minimum_sites==20797L,labels$maximum_sites==21849L,
          all(sprintf("%.2f",100*c(weight[1:2],gap[3:4]))==c("32.25","67.75","8.72","5.51")))

# 3. Trace the local links and returned products in the review. The
# check preceded later edits to some notes. Check the surviving files.
for (path in list.files(archive,pattern="[.]md$",full.names=TRUE)) {
  file <- paste(readLines(path,warn=FALSE),collapse="\n")
  seen <- regmatches(file,gregexpr("\\]\\([^)]+\\)",file))[[1]]
  targets <- sub("#.*$","",substr(seen,3,nchar(seen)-1))
  local <- targets[!startsWith(targets,"https://")]
  missing <- local[!file.exists(file.path(archive,local))]
  cat(basename(path),length(targets),"links,",length(missing),"missing\n")
  if (length(missing)) stop(paste(missing,collapse=", "))
}
paths <- c(list.files(results,full.names=TRUE),file.path(archive,c("alternatives.pdf","alternatives.png")))
for (p in paths) {
  sha <- digest::digest(file=p,algo="sha256")
  if (!any(startsWith(original,sha))) stop("A different release of ",p)
}
cat(length(paths),"returned outputs match the release record\n")
save_comparison(rbind(a,b,curve),"verification/external/57x14.tsv")
