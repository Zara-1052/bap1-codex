# Score and table agreement for the published run, followed by the
# independent figure and exact-slot transformations. Count and direction
# fields are exact. Allow 5e-12 for binary64 reductions. The 117 archived
# Markdown table rows must be identical strings at their printed precision.
library(data.table)
source("24_normalization/bin_matrices.R")
source("verification/chromatin/compare_tables.R")
source("shared/decimal_input.R")
root <- "24_normalization/tables"
base <- "../reviews/opus_audit/norm_compare"
ref <- file.path(base,"results")
audit <- file.path(base,"verify/results")
read_section <- function(path,chars=character()) {
  d <- fread(path,integer64="double",na.strings=c("NA",""),colClasses=if (length(chars)) list(character=chars) else NULL)
  for (key in names(d)[vapply(d,is.character,TRUE)])
    set(d,i=which(d[[key]]==""),j=key,value=NA_character_)
  d
}

source("24_normalization/method_labels.R")
for (stem in c("duplicate_spread","depth_stability_by_unit","depth_stability_summary")) {
  file <- paste0(stem,".tsv")
  a <- read_section(file.path(root,file))
  b <- read_section(file.path(ref,file))
  key <- switch(stem,duplicate_spread=c("mark","method"),depth_stability_by_unit=c("method","unit","depth","seed"),
             depth_stability_summary="method")
  fields <- setdiff(names(a),c(key,"system","mark","n_duplicate_pairs"))
  compare_tables(paste0("24ns_",stem),a,b,key,fields,atol=5e-12)
}
a <- read_section(file.path(root,"independent/esc_two_truths.tsv"))
b <- read_section(file.path(audit,"esc_two_truths.tsv"))
key <- c("mark","method","source")
compare_tables("24ns_truths",a[startsWith(method,"TRUTH")],b[startsWith(method,"TRUTH")],key)
convert <- function(x) {
  d <- x[!startsWith(method,"TRUTH")]
  d[,pair1:=as.numeric(pair1)]
  d[,pair2:=as.numeric(pair2)]
  d
}
compare_tables("24ns_scored",convert(a),convert(b),key,setdiff(names(a),key),atol=5e-12)
report <- function(path) grep("^[|]",readLines(file.path(path,"report_tables.md")),value=TRUE)
stopifnot(identical(report(root),report(ref)))
cat("All",length(report(root)),"Markdown rows exact\n")
for (kind in c("historical","exact")) {
  input <- if (kind=="historical") ref else file.path(root,"exact")
  output <- if (kind=="historical") file.path(root,"plot") else file.path(root,"exact/plot")
  dates <- read_section(file.path(input,"adult_offsets_by_date.tsv"))[method %in% adult_methods]
  dates[,y:=match(method,adult_methods)-1+c(H2AK119ub=-.22,H3K27ac=0,H3K27me3=.22)[mark]]
  reference <- read_section(file.path(input,"esc_benchmark.tsv"))
  expected <- reference[method %in% esc_methods]
  expected[,y:=match(method,esc_methods)-1+c(H2AK119ub=-.15,H3K27me3=.15)[mark]]
  panels <- list(adult=dates,date_means=dates[,.(S=mean(S)),by=.(method,mark,y)],
           esc=expected,reference=reference[method=="a_true"])
  for (k in names(panels)) {
    x <- read_section(file.path(output,paste0(k,".tsv")))
    y <- panels[[k]]
    key <- intersect(c("mark","method","unit"),names(y))
    compare_tables(paste0("24nu_",kind,"_",k),x,y,key,setdiff(names(y),c(key,"system")),atol=5e-12)
  }
  classes <- read_section(file.path(input,"class_effects_summary.tsv"))[
      mark=="H2AK119ub" & system=="adult" & method %in% adult_methods]
  carry <- dates[method=="M0_ecoli_carryover",mean(S)]
  plotted <- read_section(file.path(output,"classes.tsv"),"label")
  stopifnot(nrow(plotted)==15L*9L,!anyDuplicated(plotted,by=c("method","class")))
  for (j in seq_len(nrow(plotted))) {
    row <- plotted[j]
    target <- if (row$method=="M0_ecoli_carryover") classes[method=="M1_depth"][[row$class]]+carry else
                     classes[method==row$method][[row$class]]
    stopifnot(length(target)==1L,abs(row$effect-target)<5e-12,row$x==match(row$class,names(classes_shown)),
       row$y==match(row$method,adult_methods)-1L,row$label==sprintf("%+.2f",target),
       row$ink==if (abs(target)>.8) "white" else "#1A2530")
  }
  sweep <- read_section(file.path(ref,"peak_calls_offset_sweep_H2AK119ub.tsv"))
  chart <- read_section(file.path(output,"sweep.tsv"))
  stopifnot(nrow(chart)==2*nrow(sweep))
  calls <- read_section(file.path(input,"peak_calls_H2AK119ub.tsv"))[design=="genotype"]
  points <- read_section(file.path(output,"method_calls.tsv"))
  signs <- read_section(file.path(output,"reference_positions.tsv"))
  stopifnot(nrow(points)==12L,nrow(signs)==6L)
  for (direction_id in c("up","down")) {
    line <- chart[direction==direction_id]
    stopifnot(all(abs(line$S-sweep$S)<1e-14),all(line$n==sweep[[direction_id]]))
    selected <- points[direction==direction_id]
    index <- match(selected$method,calls$method)
    stopifnot(!anyNA(index),all(selected$n==calls[[direction_id]][index]))
  }
  x <- dates[mark=="H2AK119ub",.(S=mean(S)),by=method]
  stopifnot(all(abs(signs$S-x$S[match(signs$method,x$method)])<5e-12),
            all(signs$label==points_shown[signs$method]))
  cat(kind,"four-panel transformations verified\n")
}

