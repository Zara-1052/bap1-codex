# Rscript verification/rna/check_65_overlap_membership.R (mariner_env).
# Validate every eligible and dropped site, peak direction, partner, width bin
# and outcome across primary and alternative geometries.
source("verification/rna/overlap_checks.R")
bounds <- file.path(reference,"bounds")
get_ref <- function(key) read_o(paste0(key,".tsv.gz"),bounds)
weights <- readRDS(file.path(overlap,"bootstrap.rds"))
check(as.data.frame(weights),get_ref("bootstrap"),"all 10000 chromosome resamples")
raw <- readRDS(file.path(overlap,"reports.rds"))
geometry <- readRDS(file.path(overlap,"geometry.rds"))
for (key in names(raw)) {
  x <- subset(raw[[key]],autosome)
  expected <- get_ref(key)
  check(x[names(expected)],expected,paste(key,"all input fields"),hits="FDR",signed=c("Fold","dc"))
  for (mode in names(geometry)) {
    d <- geometry[[mode]][[key]]
    expected <- get_ref(paste(key,mode,sep="_"))
    fields <- c("row","chrom","start","end","Fold","FDR","label")
    check(d[fields],expected[fields],paste(key,mode),hits="FDR",signed="Fold")
  }
}
x <- read_o("labels.tsv")
check(x,read_o("labels.tsv",fixed),"all staged memberships",key=c("series","assay","direction"))
# The independent labels are compared by full BED coordinates against
# the surviving staged sets rather than by reported numbers alone.
staged <- read_o("original_membership.tsv.gz")
mask <- readRDS(file.path(overlap,"control_marks.rds"))$mask
for (i in seq_len(nrow(x))) {
  case <- x[i,]
  y <- staged[staged$series==case$series & staged$assay==case$assay &
        staged$direction==case$direction & staged$staged,]
  if (case$series=="adult") {
    k <- if (case$assay=="GenoLate") "K119ub" else case$assay
    name <- paste0(k,if (case$direction=="up") "_up" else "_down")
    root <- "261101_HM_crosswise"
  } else {
    name <- paste(case$assay,case$direction,sep="_")
    root <- "261023_H2Aub_fullpeak_rerun"
  }
  d <- read.table(file.path(run_folder,root,"beds",paste0(name,".bed")),
             col.names=c("chrom","start","end"))
  keep <- logical(nrow(d))
  for (chr in unique(d$chrom)) {
    k <- d$chrom==chr
    before <- findInterval(d$end[k],sort(mask$start[mask$chrom==chr]),left.open=TRUE)
    ended <- findInterval(d$start[k],sort(mask$end[mask$chrom==chr]))
    keep[k] <- before==ended
  }
  check(y[names(d)],d[keep,],paste(root,name),key=names(d))
}
rm(geometry,raw)
links <- readRDS(file.path(overlap,"links.rds"))
bins <- readRDS(file.path(overlap,"width_bins.rds"))
context_bins <- readRDS(file.path(overlap,"context_bins.rds"))
for (key in names(links$tables)) {
  x <- links$tables[[key]]
  ref <- get_ref(key)
  fields <- c("chrom","start","end","row","label","Fold","FDR","up","dn","other","partner_row")
  check(x[fields],ref[fields],key,hits="FDR",signed="Fold")
  if (links$primary[[key]]) {
    z <- expected <- NULL
    # Includes direct and reciprocal sign, Fold and FDR, and missing partners.
    if (!exists("saved",inherits=FALSE)) saved <- read_o("membership.tsv.gz",fixed)
    z <- saved[saved$series==x$series[1] & saved$query==x$query[1] & saved$target==x$target[1],]
    check(x[names(z)],z,paste(key,"membership"),hits=c("FDR","partner_FDR"),signed=c("Fold","partner_Fold"))
  }
  for (choice in c("all","target","reciprocal")) {
    name <- paste(key,choice,sep="_")
    if (!name %in% names(bins)) next
    actual <- bins[[name]]
    col <- ref[[paste0(choice,"_bin")]]
    use <- !is.na(col)
    expected <- data.frame(row=ref$row[use],bin=col[use])
    check(actual,expected,paste(name,"strata"),key="row")
  }
  if (x$query[1]=="Dev" && x$geometry[1]=="full") {
    for (choice in c("all","reciprocal")) for (label in c("ac_only","me3_only","neither","both")) {
      name <- paste(x$target[1],choice,label,sep="_")
      if (!name %in% names(context_bins)) next
      suffix <- if (choice=="all") "_bin" else "_recip_bin"
      v <- ref[[paste0(label,suffix)]]
      selected <- !is.na(v)
      check(context_bins[[name]],data.frame(row=ref$row[selected],bin=v[selected]),
           paste(name,"conditional bins"),key="row")
    }
  }
  cat(key,nrow(x),"rows checked\n")
}
stopifnot(nrow(saved)==713226,nrow(read_o("membership.tsv.gz"))==713226)
save_checks("overlap_membership")
