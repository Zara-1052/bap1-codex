# Rscript verification/external/check_79ce.R
# At identical sites arithmetic on integer-derived percentages is exact.
# Use 1e-10 for covariances, bounds and intervals and 1e-14 for individual
# residual weights (unit slope is checked within 1e-10 in 79d). The text
# has 12 digits. Count, sign and tie labels are always exact.
source("verification/core/compare.R")
source("79_same_sites/linked_sites.R")
source("79_same_sites/ambiguity.R")
replay <- "verification/external/iterations/79"
old <- "../reviews/audit_primary"
read_here <- function(f) read_tsv(file.path(same_tables,f))
capture <- function(name) read_parquet(file.path(replay,paste0(name,".parquet")))
tests <- list()
selected <- readRDS(file.path(same_tables,"per_site.rds"))
selected$chrom <- NULL
ref <- capture("agreement_per_cpg")
keys <- c("depth","screen","panel_index")
tests$individual <- compare_tables(selected,ref,"individual",keys)
stopifnot(!anyDuplicated(selected[keys]))
omitted <- read_here("agreement_omitted.tsv.gz")
keys <- c("depth","screen","omit")
tests$omit <- compare_tables(omitted,capture("agreement_omitted"),"omissions",keys,
                             setdiff(names(omitted),keys),1e-10)
for (name in c("agreement","agreement_sites","unknown")) {
  x <- read_here(paste0(name,".tsv"))
  target <- capture(name)
  printed <- read_tsv(file.path(old,paste0(name,".tsv")))
  keys <- switch(name,agreement=c("depth","metric"),agreement_sites=c("depth","screen"),
                    unknown=c("rule","label","field","extra_included"))
  if (name=="unknown") printed$extra_included <- as.logical(printed$extra_included)
  approximate <- switch(name,agreement=c("mean","lo","hi"),
      agreement_sites=names(x)[-(1:8)],unknown=c("measured","lo","hi","motif_lo","motif_hi"))
  tests[[name]] <- compare_tables(x,target,name,keys,approximate,1e-10)
  tests[[paste(name,"printed")]] <- compare_tables(x,printed,paste(name,"printed"),keys,approximate,1e-10,5.1e-12)
}
# All 2.3 million nonzero weights in source order, independently
# recovered by their sample IDs and zero-based panel indices.
weights <- readRDS(file.path(same_tables,"influence.rds"))
leverage <- capture("leverage")
matched <- 0L
for (name in names(weights)) {
  w <- weights[[name]]
  terms <- strsplit(name," ",fixed=TRUE)[[1]]
  ref <- leverage[leverage$rule==terms[1] & leverage$label==terms[2], ]
  reference <- ref[c("sample","panel_index","w")]
  at <- which(w!=0,arr.ind=TRUE)
  actual <- data.frame(sample=colnames(w)[at[,2]],panel_index=at[,1]-1L,w=w[at])
  tests[[name]] <- compare_tables(actual,reference,name,NULL,"w",1e-14)
  matched <- matched+nrow(actual)
}
stopifnot(matched==nrow(leverage))

# Enumerate the four-cell example. The unknown modified call can be M
# or H. An extra call can also be C. Grouped choices must use the same
# assignment at the two occurrences of each orientation.
fixture <- data.frame(word=c(1L,2L,2L,1L),coefficient=c(.2,-.2,.5,-.5),
       M=c(3,0,1,2),H=c(1,1,1,2),T=c(5,2,3,5),C=c(3,3,3,0),total=c(9,6,7,6))
extrema <- list()
for (include in c(FALSE,TRUE)) {
  extra <- if (include) c("M","H","C") else "C"
  choices <- as.matrix(expand.grid(c(rep(list(c("M","H")),4),rep(list(extra),4)),stringsAsFactors=FALSE))
  both <- choices[,1]==choices[,4] & choices[,2]==choices[,3] &
          choices[,5]==choices[,8] & choices[,6]==choices[,7]
  denominator <- if (include) fixture$total else fixture$T+fixture$C
  m <- sweep((choices[,1:4]=="M")+(choices[,5:8]=="M"),2,fixture$M,"+")
  h <- sweep((choices[,1:4]=="H")+(choices[,5:8]=="H"),2,fixture$H,"+")
  for (field in names(call_scores)) {
    values <- switch(field,M=m,H=h,T=m+h,M_minus_halfT=.5*(m-h))
    y <- 100*drop(values%*%(fixture$coefficient/denominator))
    predicted <- classification_range(fixture,field,include)
    expected <- c(range(y),range(y[both]))
    calculated <- unlist(predicted[c("lo","hi","motif_lo","motif_hi")],use.names=FALSE)
    stopifnot(max(abs(expected-calculated))<1e-10)
    extrema[[paste(field,include)]] <- data.frame(field,include,n=length(y),constrained=sum(both),
                endpoint=c("lo","hi","motif_lo","motif_hi"),expected,calculated)
  }
}
write_precise(do.call(rbind,extrema),"verification/external/79e_enumeration.tsv")

# Compare reconstructed quantities to the preceding R sections, in
# addition to the independent source replay.
bounds <- read_here("unknown.tsv")
stopifnot(all(bounds$lo<=bounds$motif_lo+1e-12),all(bounds$hi>=bounds$motif_hi-1e-12),
          all(bounds$hi[bounds$field!="M_minus_halfT"]<0))
slopes <- read_tsv(file.path(evoc_tables,"estimates.tsv.gz"))
rates <- read_tsv(file.path(evoc_tables,"rates.tsv.gz"))
for (i in seq_len(nrow(bounds))) {
  b <- bounds[i, ]
  if (b$label=="A") {
    r <- subset(slopes,group=="gain" & rule==b$rule & field==b$field & contrast=="adult" & term=="A")
  } else {
    r <- subset(rates,group=="gain" & rule==b$rule & chemical==b$field & effect=="adult" &
                method=="strong" & side=="gap")
  }
  stopifnot(nrow(r)==1L,abs(r$value-b$measured)<1e-9)
}
s <- read_here("agreement_sites.tsv")
a <- read_here("agreement.tsv")
stopifnot(all(s$both_negative+s$both_positive+s$opposed==s$no_tie),
          all(s$no_tie+s$one_or_two_ties==s$sites),
          max(abs((s$both_negative+s$both_positive)/s$no_tie-s$same_given_nonzero))<1e-12)
for (d in c(1L,3L)) {
  r <- a[a$depth==d, ]
  stopifnot(max(abs(r$mean-colMeans(s[s$depth==d,r$metric])))<1e-10)
  for (k in c("evoC","EM")) {
    v <- r[r$metric==k,c("mean","lo","hi")]
    z <- subset(rates,group=="gain" & rule==paste0("joint",d) & effect=="adult" & side=="gap" &
            method=="strong" & chemical==if (k=="evoC") "T" else "EM")
    stopifnot(nrow(z)==1L,max(abs(unlist(v)-unlist(z[c("value","lo","hi")])))<1e-9)
  }
}
save_comparison(do.call(rbind,tests),"verification/external/79ce.tsv")
