# Verification only. Read the complete tables in their original order.
source("verification/rna/panel_checks.R")
replay <- "verification/rna/iterations/29_marker"
markers <- "29_marker/tables"
former <- "29_marker/historical"
extension <- "29_marker/extension"

# The shared IRLS fits use different stopping rules and LAPACK
# decompositions. Compare individual unit-mass weights at 2e-10 +
# 2e-9 relative. Allow 5e-8 + 5e-9 relative for summaries, percentiles
# of weighted contrasts and sample t intervals. These are far below
# 1e-5 standardized balance and the printed precision. Retain all
# changes in signs and interval decisions explicitly. Unadjusted
# densities, tied ranks and locus-specific fractions use 1e-12.
marker_check <- function(file,compare_to,tag) {
  x <- read_panel_check(file)
  y <- read_panel_check(compare_to)
  name <- basename(compare_to)
  weight <- endsWith(name,"_weights.tsv.gz")
  unadjusted <- grepl("_(density|examples|sites)\\.tsv",name)
  atol <- if (weight) 2e-10 else if (unadjusted) 1e-12 else 5e-8
  rtol <- if (weight) 2e-9 else if (unadjusted) 1e-12 else 5e-9
  title <- paste(tag,name,sep="/")
  signs <- c("Fold","estimate","low","high","chr_low","chr_high","difference","diff",
             "contrast","rate_change","rate_lo","rate_hi","diff_lo","diff_hi","lo","hi")
  if (endsWith(name,"_contrasts.tsv")) signs <- c(signs,"ratio")
  ordinary <- compare_sheet(x,y,title,atol=atol,rtol=rtol,signed=signs,hits="FDR")
  at_one <- intersect(names(x),c("ratio_low","ratio_high","rr","rr_lo","rr_hi"))
  if ("ratio_low" %in% names(x)) at_one <- c(at_one,"ratio")
  if (length(at_one)) {
    sided <- function(z) as.data.frame(lapply(z[at_one],function(v) sign(as.numeric(v)-1)))
    decisions <- compare_sheet(sided(x),sided(y),paste0(title,"_relative_to_one"),atol=0,rtol=0)
    ordinary <- rbind(ordinary,decisions)
  }
  if ("percentile" %in% names(x)) {
    # Ranks range from 1 to 19633 in increments of 1/2. Compare the
    # exact doubled rank and both threshold decisions on all rows.
    ranks <- function(z) {
      p <- as.numeric(z$percentile)
      twice <- 2*p*19633/100+1
      stopifnot(max(abs(twice-round(twice)))<1e-8)
      data.frame(twice=round(twice),low=p<25,high=p>=75)
    }
    ordinary <- rbind(ordinary,compare_sheet(ranks(x),ranks(y),paste0(title,"_rank"),atol=0,rtol=0))
  }
  ordinary
}

# Compare the actual chromosomes in their data order and all 57,000
# multiplicities from each captured call, using 4-byte little-endian
# integers. Each distinct vector is also present in the R draw table.
int_hash <- function(x) digest::digest(writeBin(as.integer(x),raw(),size=4L,endian="little"),
                                     algo="sha256",serialize=FALSE)
draws <- as.matrix(fread(file.path(markers,"chromosome_draws.tsv.gz")))
sample_hash <- int_hash(t(draws))
draw_membership <- function(chrom) {
  labels <- sort(unique(chrom),method="radix")
  stopifnot(identical(labels,colnames(draws)))
  data.table(n=length(chrom),codes=int_hash(match(chrom,labels)-1L),sample=sample_hash)
}
check_draws <- function(rows,dir) {
  input <- file.path(replay,dir)
  labels <- fread(file.path(input,"chromosomes.tsv"))
  stopifnot(identical(colnames(draws),names(labels)),all(as.matrix(labels)==draws))
  observed <- as.data.frame(rbindlist(rows))
  reference <- read_check(file.path(input,"ordered_chromosomes.tsv"))
  compare_sheet(observed,reference,paste0(dir,"_draws"),atol=0,rtol=0)
}
check_library_design <- function(x,prefix,dir) {
  file <- paste0("samples_",prefix,"_",rownames(x)[1L],".tsv")
  reference <- fread(file.path(replay,dir,file),header=TRUE)
  stopifnot(identical(reference$key,rownames(x)),ncol(reference)==1+ncol(x))
  y <- as.matrix(reference[,-1L])
  data.frame(branch=dir,file,n=nrow(x),columns=ncol(x),changed=sum(x!=y))
}
# Compare the full pre-standardization model matrix and target. With
# 17-digit text, 1e-12 absolute plus relative permits only decimal and
# logarithm rounding. Exact input bit patterns differ after repeated
# pandas text conversions. Indicators and targets must match exactly.
check_design <- function(choice,j,branch) {
  file <- file.path(replay,branch,sprintf("design_%02d.npz",j))
  original <- read_npz(file)
  x <- choice$design
  stopifnot(all(as.integer(choice$high)==original$y),nrow(x)==length(original$y))
  if (ncol(x)) {
    stopifnot(identical(as.character(original$names),colnames(x)),identical(dim(x),dim(original$x)))
    test <- abs(x-original$x)
    binary <- vapply(seq_len(ncol(x)),function(col)all(original$x[,col] %in% 0:1),TRUE)
    bound <- 1e-12+1e-12*abs(original$x)
    bound[,binary] <- 0
    diff <- sum(test>bound)
    k <- which(test==max(test),arr.ind=TRUE)[1L,]
    record <- data.frame(branch=branch,index=j,n=nrow(x),features=ncol(x),
        largest=max(test),row=k[1L],feature=colnames(x)[k[2L]],outside=diff)
  } else {
    stopifnot(length(original$x)==0)
    record <- data.frame(branch=branch,index=j,n=nrow(x),features=0L,
        largest=0,row=NA_integer_,feature=NA_character_,outside=0L)
  }
  record
}
