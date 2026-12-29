# 56_strand_audit/strand_groups.R
# One common set of sequence bins for every pilot outcome. A row
# with no depth contributes to coverage, never to an observed rate.
source("56_strand_audit/audit_inputs.R")
word_totals <- function(chr) file.path("56_strand_audit/aggregates",paste0(chr,".rds"))
group_names <- c("gain","loss","stable","gain1","gain2","intersection","no_repeat","matched")

# Alternative P12 screens from the same laboratory panel share
# the mouse pair and contribute half weight each. Matching uses
# all laboratory sites, before requiring any pilot coverage.
screen_weights <- function(d,pair) {
  age <- d$change[,2L*pair-c(1,0)]
  gain <- age>=20
  weights <- list(gain=rowMeans(gain),loss=rowMeans(age<= -20),stable=rowMeans(abs(age)<=5),
         gain1=as.numeric(gain[,1]),gain2=as.numeric(gain[,2]),
         intersection=as.numeric(gain[,1] & gain[,2]),no_repeat=rowMeans(gain)*(!d$repeat_flag))
  decile <- pmin(9L,pmax(0L,d$adult[,pair]%/%10))
  total <- function(w) vapply(0:9,function(k) sum((w*d$n)[decile==k]),0)
  numerator <- total(weights$gain)
  denominator <- total(weights$stable)
  stopifnot(min(denominator)>0)
  ratio <- numerator/denominator
  weights$matched <- weights$stable*ratio[decile+1L]
  stopifnot(max(abs(total(weights$matched)-numerator))<1e-7)
  list(weight=weights,bins=data.frame(pair,lower=10L*(0:9),numerator,denominator,ratio))
}
# Return one row per sequence with sums for control and mutant.
# Products 10 and 01 stand for the probabilities of opposite outcomes
# on two independent draws, conditional on positive coverage.
summarize_words <- function(d,pair,weight) {
  w <- rep(weight,d$n)
  i <- which(w>0)
  w <- w[i]
  ids <- d$code[i]+1L
  samples <- 2L*pair-c(1,0)
  m <- d$counts[i,samples,,"m"]
  depth <- m+d$counts[i,samples,,"u"]
  seen <- depth>0L
  rate <- m/pmax(depth,1L)
  # Empty bins are needed for the exact sequence match. Keep the
  # summation order of source rows for dense and sparse subsets alike.
  histogram <- function(take=NULL,y=NULL) {
    if (is.null(take)) take <- rep(TRUE,length(i))
    out <- numeric(4096L)
    if (!any(take)) return(out)
    values <- if (is.null(y)) w[take] else w[take]*y[take]
    out[unique(ids[take])] <- rowsum(values,ids[take],reorder=FALSE)[,1]
    out
  }
  values <- list(grid=histogram())
  for (j in 1:2) {
    tag <- c("c","m")[j]
    plus <- rate[,j,1]
    minus <- rate[,j,2]
    yes <- seen[,j,1]
    no <- seen[,j,2]
    values[[paste0(tag,"asym")]] <- histogram(y=as.integer(yes)-as.integer(no))
    values[[paste0(tag,"strand")]] <- histogram(y=as.integer(yes)+as.integer(no))
    for (test in c("both","one")) {
      valid <- if (test=="both") yes & no else depth[,j,1]==1L & depth[,j,2]==1L
      name <- paste0(tag,test)
      values[[name]] <- histogram(valid)
      values[[paste0(name,"diff")]] <- histogram(valid,plus-minus)
      values[[paste0(name,"total")]] <- histogram(valid,(plus+minus)/2)
      values[[paste0(name,"10")]] <- histogram(valid,plus*(1-minus))
      values[[paste0(name,"01")]] <- histogram(valid,minus*(1-plus))
    }
  }
  # At disjoint sites both mice must have coverage only on the
  # same side. Here a discordance compares mutant with control.
  for (side in 1:2) {
    tag <- c("plus","minus")[side]
    keep <- seen[,1,side] & seen[,2,side] & !seen[,1,3-side] & !seen[,2,3-side]
    ctrl <- rate[,1,side]
    mut <- rate[,2,side]
    values[[tag]] <- histogram(keep)
    values[[paste0(tag,"diff")]] <- histogram(keep,mut-ctrl)
    values[[paste0(tag,"10")]] <- histogram(keep,mut*(1-ctrl))
    values[[paste0(tag,"01")]] <- histogram(keep,ctrl*(1-mut))
  }
  do.call(cbind,values)
}
# For one pair and group return one chromosome-by-word matrix for
# each outcome, in the fixed ordering of the 19 autosomes.
load_groups <- function() {
  files <- lapply(autosomes,function(chr) readRDS(word_totals(chr)))
  keys <- names(files[[1]])
  result <- list()
  for (key in keys) {
    fields <- colnames(files[[1]][[key]])
    result[[key]] <- setNames(lapply(fields,function(field) {
      m <- do.call(rbind,lapply(files,function(x) x[[key]][,field]))
      rownames(m) <- autosomes
      m
    }),fields)
  }
  result
}
