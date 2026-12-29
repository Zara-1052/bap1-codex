# 58_evoc/specificity_inputs.R
source("58_evoc/paired_assays.R")
specific_groups <- c("gain","loss","stable","gain_KR","gain_Aclow","background")
responses <- c("T","M","H","depth")

# Join alternative six-base scores to the full octamer at each
# requested CpG. Keep exactly the same site ordering as 58c.
specificity_data <- function() {
  data <- paired_strands()
  context <- readRDS(file.path(evoc_tables,"context.rds"))
  table <- read.delim(file.path(evoc_tables,"alternative_profiles.tsv"))
  extra <- c("A2","T3_loss","T3_ace","D1_HM","D1_OH","D1_UM")
  ix <- data$panel$code+1L
  stopifnot(identical(context$chrom,data$panel$chrom),all(context$start==data$panel$pos0),
            all(table$code[ix]==data$panel$code),all(context$word==table$word[ix]))
  data$context <- context
  data$scores <- cbind(data$design[,-1],as.matrix(table[ix,extra]))
  data$quiet <- abs(data$scores[,"T3_loss"])<.5 & abs(data$scores[,"T3_ace"])<.5
  data
}
# One column per pool within each response, in P12 C/M then adult
# C/M order. Never take a logarithm on a missing strand.
side_outcomes <- function(data,job) {
  n <- data$depth[,job$test,,drop=FALSE]
  valid <- data$common>=1
  depth <- matrix(NA_real_,nrow(n),4)
  depth[valid,] <- log2(n[valid,,1]/n[valid,,2])
  y <- data$value[,job$test,,1:3,drop=FALSE]
  gaps <- y[,,1,]-y[,,2,]
  out <- matrix(c(gaps,depth),nrow=nrow(n))
  stopifnot(all(is.finite(out[valid,])))
  out
}
# Retain all 19 omissions for the four original pools before
# deriving development and genotype effects. Require every assignment.
specific_fit <- function(group,method,coef,values) {
  stopifnot(nrow(values)==20,ncol(values)==16,all(is.finite(values)))
  list(key=data.frame(group,method,coef),values=values)
}
summarize_specific <- function(fits,jobs) {
  common <- Reduce(intersect,lapply(fits,names))
  pool <- lapply(c("early","adult"),function(age) vapply(jobs,function(j) paste0(j$sex,3L-j[[age]]),""))
  dplyr::bind_rows(lapply(common,function(k) {
    records <- lapply(fits,"[[",k)
    changes <- lapply(records,function(z)
      do.call(cbind,lapply(0:3,function(i) normal_changes(z$values[,4*i+1:4]))))
    avg <- Reduce("+",changes)/8
    point <- do.call(rbind,lapply(changes,function(x) x[1,]))
    omitted <- avg[-1,,drop=FALSE]
    half <- qt(.975,18)*sqrt(18/19*colSums(sweep(omitted,2,colMeans(omitted))^2))
    fixed <- avg[1,]
    effects <- rep(development_terms,4)
    by_pool <- matrix(NA_real_,length(effects),4,dimnames=list(NULL,c("F2","M2","F1","M1")))
    for (a in 1:2) {
      i <- startsWith(effects,c("P12","adult")[a])
      pair <- rowsum(point[,i],pool[[a]])/2
      by_pool[i,] <- t(pair[colnames(by_pool),])
    }
    data.frame(records[[1]]$key[rep(1,length(effects)),],effect=effects,field=rep(responses,each=9),
       value=fixed,lo=fixed-half,hi=fixed+half,by_pool,row.names=NULL)
  }))
}
# A distinct count at every chromosome omission is required for
# a word to enter the corresponding matched mean.
balanced_gap <- function(strata,orientation,eligible,values,chrom) {
  id <- which(eligible & orientation!=0)
  word <- strata[id]
  side <- orientation[id]
  z <- cbind(n=1,values[id,,drop=FALSE])
  stopifnot(all(abs(side)==1),all(is.finite(z)))
  k <- match(word,sort(unique(word)))
  slot <- 2L*k-(side>0)
  aggregate <- function(i) {
    totals <- matrix(0,2L*max(k),ncol(z))
    if (length(i)) {
      observed <- rowsum(z[i,,drop=FALSE],slot[i])
      totals[as.integer(rownames(observed)),] <- observed
    }
    totals
  }
  total <- aggregate(seq_along(id))
  positive <- seq.int(1L,nrow(total),2L)
  negative <- positive+1L
  response <- matrix(0,20L,ncol(values))
  for (omit in 0:19) {
    v <- if (omit==0L) total else total-aggregate(which(chrom[id]==omit))
    common <- pmin(v[positive,1],v[negative,1])
    n <- sum(common)
    if (n<35) return(NULL)
    take <- common>0
    plus <- v[positive[take],,drop=FALSE]
    minus <- v[negative[take],,drop=FALSE]
    if (omit==0L) support <- data.frame(plus=sum(plus[,1]),minus=sum(minus[,1]),common=n,
                                        shared_strata=sum(take))
    delta <- plus[,-1,drop=FALSE]/plus[,1]-minus[,-1,drop=FALSE]/minus[,1]
    response[omit+1L,] <- colSums(delta*common[take])/(2*n)
  }
  list(values=response,support=support)
}
