# Rscript verification/rna/check_94n05b.R in mariner_env from research/R.
source("verification/rna/scale_checks.R")
library(edgeR)
stopifnot(as.character(packageVersion("edgeR"))=="4.4.0")
stages <- read_scale("choices_by_date.tsv")
fits <- readRDS(file.path(tables,"changed_weights.rds"))
support <- read_scale("bin_crosswalk.tsv.gz")
y <- readRDS(file.path(normalization,"matrices/adult_H2AK119ub.rds"))$kb10
x <- y[support$chapter_24,]
depth <- colSums(y)
libraries <- read_scale("libraries.tsv")
stopifnot(identical(colnames(x),libraries$public_name))
dates <- sort(unique(libraries$collection_date))
raw <- list()
# Extract original edgeR rank memberships without changing the installation.
code <- deparse(edgeR:::.calcFactorTMM)
i <- grep("if (doWeighting)",code,fixed=TRUE)
stopifnot(length(i)==1L)
code <- sub("return(1)","return(integer())",code,fixed=TRUE)
mask <- eval(parse(text=append(code,"    return(which(fin)[keep])",after=i-1L)))
reference <- read_scale("sibling_offsets.tsv")
for (v in c("original","exact")) {
  id <- if (v=="original") "chapter_24" else "exact_support"
  d <- subset(stages,step==id)
  for (metric in c("M4a_tmm_bins10k","M5_median_ratio_bins10k")) {
    field <- if (startsWith(metric,"M4a")) "x_tmm" else "x_rle"
    z <- subset(reference,method==metric & version==v)
    tag <- paste(id,field)
    raw[[tag]] <- part4(tag,d[[field]],z$chapter_24[match(d$date,z$date)],1e-10,sign_test=TRUE)
    if (v=="original") raw[[field]] <- part4(paste("review",field),subset(stages,step=="review")[[field]],
                                          z$this_review[match(d$date,z$date)],1e-10,sign_test=TRUE)
  }
  select <- if (v=="original") support$earlier_keep else support$half_readable
  ix <- which(select & rowSums(x)>0)
  z <- x[ix,]
  ref <- match(unique(d$reference),colnames(x))
  u <- edgeR::calcNormFactors(z,lib.size=depth)
  raw[[paste(id,"reference")]] <- part4(paste(id,"auto and explicit TMM reference"),u,
                edgeR::calcNormFactors(z,lib.size=depth,refColumn=ref),0)
  for (j in seq_len(ncol(x))) {
    key <- colnames(x)[j]
    expected <- ix[mask(z[,j],z[,ref],depth[j],depth[ref])]
    tag <- paste(id,key)
    raw[[tag]] <- part4(paste(tag,"used"),fits[[id]]$selected[[key]],expected)
  }
}
# Check the paired weighting steps against the installed function with
# the same depth, omitting no extra rows during selection.
ix <- which(support$earlier_keep)
for (id in c("rank_trim","weighted")) {
  values <- list()
  selected <- fits[[id]]$selected
  for (pair in names(selected)) {
    j <- match(strsplit(pair," ",fixed=TRUE)[[1]],colnames(x))
    a <- x[ix,j[1]]
    b <- x[ix,j[2]]
    tag <- paste(id,pair)
    raw[[tag]] <- part4(tag,selected[[pair]],ix[mask(a,b,depth[j[1]],depth[j[2]])])
    value <- edgeR:::.calcFactorTMM(a,b,depth[j[1]],depth[j[2]],doWeighting=id=="weighted")
    values[[pair]] <- data.frame(date=libraries$collection_date[j[1]],estimate=-log2(value))
  }
  expected <- aggregate(estimate~date,do.call(rbind,values),mean)
  raw[[id]] <- part4(id,subset(stages,step==id)$x_tmm,expected$estimate,1e-10,sign_test=TRUE)
}
# The inclusive pair calculations must select the same bins as the
# original independent implementation, including ties at both endpoints.
order <- subset(read_scale("trimmed_pairs.tsv"),width==10000L)
for (i in seq_len(nrow(order))) {
  ref <- read_npz(file.path(replay,paste0("tmm",order$index[i],".npz")))
  ids <- which(support$keep)[ref$keep][ref$selected]
  pair <- paste(order$mut[i],order$ctrl[i])
  raw[[pair]] <- part4(paste(pair,"original pair selection"),fits$review$selected[[pair]],ids)
}
scale_summary(raw,"05b")
