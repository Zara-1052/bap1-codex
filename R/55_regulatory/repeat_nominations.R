# 55_regulatory/repeat_nominations.R
# A nomination is one mark exceeding its own threshold in one collection.
# The other collection enters only after the candidate windows are specified.
source("45_acquisition/trajectories.R")
source("45_acquisition/genomic_intervals.R")
source("shared/age_effects.R")
source("shared/precision.R")
marks <- c("k4","ring","ac","atac")
libraries_per_genotype <- list(small=c(1,1,1,3),large=c(2,3,4,3),pooled=c(3,3,5,6))
labels <- c("p12_WT","adult_WT","p12_effect","adult_effect","interaction","M","H",
            "lower5","higher5","holds_both","holds_ac","held_K","held_R","held_A","held_ATAC","ub_gain")

collection_panel <- function(chr,collections) {
  counts <- readRDS(file.path(collections,paste0(chr,".rds")))
  x <- read_500(chr)
  keep <- x$clean & x$wide & x$n>=5L
  fields <- c("n","ub_gain","ub_loss","visible","gc",paste0("total",0:15),paste0("hmc",0:15),paste0("mc",0:15))
  stopifnot(all(counts$chrom==chr),sum(keep)==nrow(counts),all(x$start[keep]==counts$start))
  cbind(counts,x[keep,fields])
}
read_responses <- function(x,collection,rule) {
  suffix <- if (collection=="pooled") "_d" else paste0("_",collection)
  depth <- if (collection=="pooled") "_pool" else paste0(suffix,"_pool")
  fc <- as.matrix(x[paste0(marks,suffix)])
  n <- as.matrix(x[paste0(marks,depth)])
  minimum <- switch(rule,depth=3*libraries_per_genotype[[collection]],main=rep(10,4),none=rep(0,4))
  # H3K27ac is the only mark for which we nominate decreases.
  signal <- sweep(fc,2,c(1,1,-1,1),"*")>.5 & sweep(n,2,minimum,">=")
  colnames(signal) <- marks
  list(changes=fc,flags=signal)
}
# Screen on two controls per age. Evaluate on the other two and their
# matched mutants, pooling sexes here before any five-point call.
held_profile <- function(x,early,late,pools) {
  roles <- age_roles(early,late,pools)
  pair <- function(mark,index) (x[[paste0(mark,index[1]-1L)]]+x[[paste0(mark,index[2]-1L)]])/2
  screen <- function(mark) cbind(pair(mark,roles$screen[1:2]),pair(mark,roles$screen[3:4]))
  test <- function(mark,i) pair(mark,roles$test[i, ])
  t <- screen("total")
  h <- screen("hmc")
  y <- test("total",1)
  a <- test("total",3)
  young <- test("total",2)-y
  adult <- test("total",4)-a
  values <- cbind(y,a,young,adult,adult-young,test("mc",4)-test("mc",3),test("hmc",4)-test("hmc",3),
                  adult< -5-1e-6,adult>5+1e-6)
  shift <- t[,2]-t[,1]
  age <- list(all=rep(TRUE,length(shift)),gain=shift>=20,loss=shift<= -20,stable=abs(shift)<=5)
  age$middle <- !(age$gain | age$loss | age$stable)
  b <- floor(t/10)
  d <- floor(h/5)
  cell <- ((b[,1]*12+b[,2])*22+d[,1])*22+d[,2]
  stopifnot(min(t)>=0,max(t)<=100.001,max(d)<=20)
  list(age=age,values=values,cell=as.integer(cell))
}

# In each shared bin give all groups the smallest group's mass. Return
# the arms and their direct contrast for the full genome and 19 omissions.
common_bins <- function(chr,bin,group,values,delta) {
  levels <- length(delta)
  id <- match(bin,sort(unique(bin)))
  cells <- matrix(tabulate((id-1L)*levels+group,nbins=levels*max(id)),ncol=levels,byrow=TRUE)
  minimum <- do.call(pmin,as.data.frame(cells))
  if (sum(minimum)<25) return(NULL)
  weight <- minimum[id]/cells[cbind(id,group)]
  stopifnot(all(is.finite(values)))
  estimates <- quality <- list()
  for (g in seq_len(levels)) {
    i <- which(group==g & weight>0)
    w <- weight[i]
    if (length(unique(chr[i]))<2L) return(NULL)
    observed <- values[i, ,drop=FALSE]
    totals <- rowsum(cbind(1,observed)*w,chr[i])
    filled <- matrix(0,19,ncol(totals))
    filled[as.integer(rownames(totals)), ] <- totals
    omitted <- jack_totals(filled)
    stopifnot(all(omitted[,1]>0),abs(omitted[1,1]-sum(minimum))<1e-4)
    z <- omitted[,-1,drop=FALSE]/omitted[,1]
    colnames(z) <- labels
    estimates[[g]] <- z
    quality[[g]] <- data.frame(eligible=sum(group==g),included=length(i),mass=sum(minimum),
        effective=sum(w)^2/sum(w^2),shared_bins=sum(minimum>0),down5=sum(observed[,8]),
        up5=sum(observed[,9]),held_both=sum(observed[,10]),held_ac=sum(observed[,11]))
  }
  direct <- Reduce("+",Map("*",estimates,delta))
  list(estimates=c(estimates,list(direct)),support=dplyr::bind_rows(quality))
}

# Compare the disjoint groups within each normal trajectory. In the
# factorial study retain acetylation overlap and give all four states
# the same control-chemistry distribution. A joint call in the other
# collection is recorded even if that collection also loses acetylation.
test_collection <- function(x,observed,split,source,depth,chr,local_region,ub) {
  nominate <- read_responses(x,source,depth)$flags
  opposite <- switch(source,small="large",large="small",pooled="pooled")
  held <- read_responses(x,opposite,if (source=="pooled") "main" else "depth")
  k <- nominate[,"k4"]
  r <- nominate[,"ring"]
  ac <- nominate[,"ac"]
  kr <- k & r & !ac
  loss <- ac & !(k & r)
  both <- k & r & ac
  held_kr <- held$flags[,"k4"] & held$flags[,"ring"]
  held_ac <- held$flags[,"ac"]
  full <- source=="pooled" || depth=="depth"
  members <- omitted <- support <- records <- values <- list()
  for (age in names(observed$age)) {
    if (!full && age!="gain") next
    j <- observed$age[[age]]
    meta <- data.frame(split,source,depth,age)
    members[[age]] <- data.frame(meta,all_regions=sum(j),KR=sum(j & kr),ac_low=sum(j & loss),
              overlap=sum(j & both),remaining=sum(j & !(kr | loss | both)))
    subsets <- list(difference=which(j & (kr | loss)))
    if (age=="gain" && full) {
      subsets$ub_gain <- which(j & ub & (kr | loss))
      subsets$factorial <- which(j)
    }
    for (design in names(subsets)) {
      i <- subsets[[design]]
      response <- cbind(observed$values[i, ],held_kr[i],held_ac[i],held$changes[i, ],ub[i])
      if (design=="factorial") {
        group <- 1L+2L*(!k[i])+(!r[i])
        delta <- c(1,-1,-1,1)
        arms <- c("both","K_only","R_only","none","interaction")
        cells <- list(four_states=observed$cell[i])
      } else {
        group <- 1L+loss[i]
        delta <- c(1,-1)
        arms <- c("KR","Ac","KR_minus_Ac")
        cells <- list(raw=rep(0L,length(i)),four_states=observed$cell[i])
        if (age %in% c("all","gain") && design=="difference") cells$same_Mb <- local_region[i]
      }
      for (weight in names(cells)) {
        info <- data.frame(meta,design,weight)
        result <- common_bins(chr[i],cells[[weight]],group,response,delta)
        key <- paste(age,design,weight)
        if (is.null(result)) {
          omitted[[key]] <- info
          next
        }
        support[[key]] <- data.frame(info,arm=head(arms,-1),result$support,row.names=NULL)
        for (h in seq_along(arms)) {
          name <- paste(key,arms[h])
          records[[name]] <- data.frame(info,arm=arms[h])
          values[[name]] <- result$estimates[[h]]
        }
      }
    }
  }
  list(members=dplyr::bind_rows(members),omitted=dplyr::bind_rows(omitted),support=dplyr::bind_rows(support),
       records=dplyr::bind_rows(records),values=unname(values))
}
