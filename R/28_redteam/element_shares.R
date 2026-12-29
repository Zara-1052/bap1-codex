# 28_redteam/element_shares.R
# Pool counts in a set of reference elements, then compare matched dates.
# The columns of each count matrix have the same order as panel$samples.
marks <- c(ub="H2AK119ubLate",ac="H3K27acLate",me1="H3K27me1Late",k4="H3K4me3")

# The first interval includes its lower endpoint. All intervals include
# their upper endpoint. A tied value takes a single assignment.
quantile_group <- function(x,n) {
  boundaries <- quantile(x,seq(0,1,length.out=n+1L),names=FALSE,type=7)
  if (anyDuplicated(boundaries)) stop("Nonunique boundaries: ",paste(boundaries,collapse=" "))
  cut(x,boundaries,include.lowest=TRUE,right=TRUE,labels=FALSE)
}

# Keep counts and denominator for each genotype inspectable. A fragment
# can contribute to several overlapping elements or several rings.
# This is a count of incidences, so no deduplication across elements.
pooled_shares <- function(panel,ids,mark,location="body_all",dates=NULL) {
  rows <- match(ids,panel$ids)
  if (anyNA(rows)) stop("Unknown element ",ids[which(is.na(rows))[1L]])
  if (anyDuplicated(rows)) stop("Repeated element ",ids[anyDuplicated(rows)])
  s <- panel$samples
  use <- which(s$mark==mark & (is.null(dates) | s$date %in% dates))
  denom <- sub("^(body|ring)_","readable_",location)
  data <- s[use,.(srr,date,genotype)]
  data[,incidences:=colSums(panel$counts[[location]][rows,use,drop=FALSE])]
  data[,readable:=s[[denom]][use]]
  data[,.(n_libraries=.N,incidences=sum(incidences),readable=sum(readable),
          share=sum(incidences)/sum(readable)),by=.(date,genotype)]
}
# A date lacking a counterpart is absent from the effect distribution.
share_effect <- function(panel,ids,mark,location="body_all",dates=NULL) {
  v <- pooled_shares(panel,ids,mark,location,dates)
  both <- v[,.(mut=share[genotype=="mut"][1L],ctrl=share[genotype=="ctrl"][1L]),by=date]
  both <- both[!is.na(mut) & !is.na(ctrl)][order(date)]
  if (!nrow(both)) stop("No date contains both genotypes for ",mark)
  setNames(log2(both$mut/both$ctrl),both$date)
}

