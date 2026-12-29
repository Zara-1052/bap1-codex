# Rscript verification/rna/check_65_cross_consequences.R (mariner_env).
# Cross-check the two displays and the effects of changing interval
# conventions from the independent source model outputs, in source order.
source("verification/rna/crossmark_checks.R")
figure <- file.path(dirname(cross),"figures")
daily <- as_date_strings(read_cross("dates.tsv",figure))
source <- as_date_strings(subset(read_cross("excess_by_date_verify.tsv",review),mapq=="q15"))
for (term in c("Target peaks","Local flanks","Remote")) {
  x <- daily[daily$region==term,]
  y <- source
  y$log_ratio <- y[[switch(term,"Target peaks"="target","Local flanks"="flank","Remote"="remote")]]
  check(x[names(y)],y,paste("date points",term),key=c("mark","date"))
}
calls <- read_cross("discoveries.tsv",figure)
source <- subset(read_cross("deseq_refs_verify_indepfilter.tsv",review),mapq=="q15" & design=="g")
source$panel <- ifelse(source$panel=="4C","H3K27me3 in H3K27ac peaks","H3K27ac in H3K27me3 peaks")
for (key in c("Gains","Losses")) {
  x <- calls[calls$direction==key,]
  y <- source
  y$sites <- if (key=="Gains") y$up else y$down
  fields <- c("panel","reference","sites","n","up","down")
  check(x[fields],y[fields],paste("bar heights",key),key=c("panel","reference"))
  stopifnot(identical(as.character(x$label),format(x$sites,big.mark=",",trim=TRUE)))
}
scores <- read_cross("selection.tsv",figure)
reference <- subset(read_cross("pca_scores.tsv"),coordinate=="lab" & method=="floor")
check(scores[names(reference)],reference,"sample PCA plot",key=c("analysis","subset","sample"))
v <- subset(read_cross("pca_summary.tsv"),coordinate=="lab" & method=="floor")
for (pc in 1:2) {
  ref <- v[v$pc==pc,]
  ref <- merge(reference[c("analysis","subset","sample")],ref,by=c("analysis","subset"))
  x <- scores[c("analysis","subset","sample")]
  x$var_explained <- scores[[paste0("variance",pc)]]
  check(x,ref[names(x)],paste("PCA axis",pc),key=c("analysis","subset","sample"))
}
changes <- read_cross("model_changes.tsv")
detail <- read_cross("decision_changes.tsv.gz")
registry <- read_cross("65_cross_fit_identity_lab.tsv","verification/rna")
read_fit <- function(version,row) {
  path <- file.path(replay,version,row$source,sprintf("fit_%03d.rds",row$index))
  d <- readRDS(path)$values
  estimate <- if ("logFC" %in% names(d)) d$logFC else d$log2FoldChange
  q <- if ("FDR" %in% names(d)) d$FDR else d$padj
  missing <- is.na(q)
  q[missing] <- 1
  list(estimate=estimate,q=q,missing=missing,
       call=ifelse(q>=.05,0,ifelse(estimate>0,1,ifelse(estimate<0,-1,0))))
}
test <- function(r) {
  old <- read_fit("models",r)
  new <- read_fit("corrected_models",r)
  stage <- switch(r$source,review="specificity_unfiltered",review_filtered="specificity_filtered",
     alternative="bulk",quiet="bulk","factorial")
  mode <- if (grepl("quiet",r$arm)) "both" else "peak"
  match_rows <- function(d) d$name==r$analysis & d$quality==r$quality &
                d$stage==stage & d$arm==r$arm & d$change==mode
  d <- changes[match_rows(changes),]
  z <- detail[match_rows(detail),]
  stopifnot(nrow(d)==1L)
  x <- readRDS(file.path(cross,"models",paste0("lab_",r$quality),r$analysis,"input.rds"))
  key <- x$lab$peak_id
  difference <- abs(new$estimate-old$estimate)
  sign_change <- sign(old$estimate)!=sign(new$estimate)
  omitted <- old$missing!=new$missing
  call_change <- old$call!=new$call
  expected <- data.frame(old_up=sum(old$call>0),new_up=sum(new$call>0),
    old_down=sum(old$call<0),new_down=sum(new$call<0),
    old_median=median(old$estimate),new_median=median(new$estimate),
    changed_calls=sum(call_change),lost=sum(call_change & new$call==0),
    gained=sum(call_change & old$call==0),reversed=sum(old$call*new$call<0),
    sign_changed=sum(sign_change),changed_filter=sum(omitted),
    largest_abs_fold=max(difference),peak_of_max=key[which.max(difference)],largest_abs_q=max(abs(new$q-old$q)))
  check(d[names(expected)],expected,paste(r$source,r$index,"consequences"))
  use <- call_change | sign_change | omitted
  stopifnot(identical(z$peak_id,key[use]),identical(as.numeric(z$old_call),as.numeric(old$call[use])),
       identical(as.numeric(z$new_call),as.numeric(new$call[use])),
       identical(as.logical(z$sign_changed),sign_change[use]),
       identical(as.logical(z$filtered_changed),omitted[use]))
}
for (i in seq_len(nrow(registry))) test(registry[i,])
stopifnot(nrow(registry)==192,nrow(changes)==232,all(changes$reversed==0))
# The remaining 40 isolate the two changes in quiet-reference fits.
# Reconcile all counts and event IDs against the saved row-level table.
id <- c("name","quality","stage","arm","change")
changes$tag <- do.call(paste,changes[id])
detail$tag <- do.call(paste,detail[id])
n <- table(factor(detail$tag[detail$old_call!=detail$new_call],levels=changes$tag))
check(data.frame(n=as.integer(n)),data.frame(n=changes$changed_calls),"all component totals")
report_cross("consequences")
