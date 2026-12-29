# 55_regulatory/pair_windows.R
# Match without reusing windows. The screen-caliper comparison uses
# means rederived from dyad counts before their single-precision export.
source("55_regulatory/dyad_audit.R")
source("shared/measurements.R")

pair_profile <- function(x) {
  index <- x$window
  size <- tabulate(index)
  # Compensated summation within each window follows the ordered file
  # calculation at a five-point threshold, including exact ties.
  average <- function(y) {
    result <- compensation <- matrix(0,length(size),ncol(y))
    first <- head(c(0L,cumsum(size)),-1L)
    for (j in seq_len(max(size))) {
      k <- which(size>=j)
      v <- y[first[k]+j, ,drop=FALSE]-compensation[k, ,drop=FALSE]
      next_sum <- result[k, ,drop=FALSE]+v
      compensation[k, ] <- (next_sum-result[k, ,drop=FALSE])-v
      result[k, ] <- next_sum
    }
    result/size
  }
  total <- average(x$values$total)
  hmc <- average(x$values$hmc)
  colnames(total) <- paste0("T",0:15)
  colnames(hmc) <- paste0("H",0:15)
  fields <- c("site","flag_both","chrom","start","n","gc","gain11","gain12","gain21","gain22","external_n")
  # T7 is already an evoC measurement. Prefix both seven-week references.
  data.frame(x$windows[fields],total,hmc,He_TAB7=x$windows$T7,He_WGBS7=x$windows$W7)
}
paired_screen <- function(z,libraries,e,a) {
  t <- z[z[[paste0("gain",e,a)]], ]
  for (age in c("P12","adult")) {
    control <- libraries$condition=="control" & libraries$stage==age
    screen <- if (age=="P12") endsWith(libraries$sample_id,paste0("-",e)) else libraries$batch==a
    first <- libraries$offset[control & screen]
    held <- libraries$offset[control & !screen]
    stopifnot(length(first)==2L,length(held)==2L,all(libraries$sex[held+1L]==c("female","male")),
              all(libraries$condition[held+5L]=="mutant"),all(libraries$sex[held+1L]==libraries$sex[held+5L]))
    for (k in c("T","H")) {
      t[[paste0(age,k)]] <- rowMeans(t[paste0(k,first)])
      t[[paste0(age,k,"_check")]] <- rowMeans(t[paste0(k,held)])
    }
    for (j in 1:2) {
      index <- held[j]
      t[[paste(age,c("F","M")[j],sep="_")]] <- t[[paste0("T",index+4L)]]-t[[paste0("T",index)]]
    }
  }
  stopifnot(all(t$adultT-t$P12T>=20-1e-5))
  t
}
# One chromosome, one DNA screen. Every allowed edge must pass all
# calipers and the 1 kb separation rule. A dummy assignment must cost
# more than all possible valid edges together, enforcing maximum size.
assign_pairs <- function(t,mode) {
  attributes <- as.matrix(t[c("P12T","adultT","P12H","adultH")])/5
  if (mode=="with_gc_n") attributes <- cbind(attributes,t$gc/25,log(t$n)/log(1.5))
  # Both external columns were scaled in single precision before
  # joining the double-precision laboratory calipers.
  if (mode=="with_He7") attributes <- cbind(attributes,float32(t$He_WGBS7/5),float32(t$He_TAB7/5))
  stopifnot(all(is.finite(attributes)),length(unique(t$chrom))==1L)
  kr <- which(t$flag_both)
  ac <- which(!t$flag_both)
  allowed <- abs(outer(t$start[kr],t$start[ac],"-"))>=1000L
  cost <- matrix(0,length(kr),length(ac))
  for (k in seq_len(ncol(attributes))) {
    delta <- outer(attributes[kr,k],attributes[ac,k],"-")
    allowed <- allowed & abs(delta)<=1+1e-10
    cost <- cost+delta^2
  }
  penalty <- (1+length(kr))*ncol(attributes)+1
  cost[!allowed] <- 2*penalty
  problem <- cbind(cost,matrix(penalty,length(kr),length(kr)))
  opt <- reticulate::import("scipy.optimize",convert=FALSE)
  sparse <- reticulate::import("scipy.sparse",convert=FALSE)
  answer <- opt$linear_sum_assignment(problem)
  row <- array_from_file(answer[[0L]])+1L
  col <- array_from_file(answer[[1L]])+1L
  use <- which(col<=length(ac))
  i <- row[use]
  j <- col[use]
  cardinality <- sparse$csgraph$maximum_bipartite_matching(sparse$csr_matrix(allowed))
  stopifnot(all(allowed[cbind(i,j)]),length(i)==sum(array_from_file(cardinality)>=0))
  list(pairs=data.frame(KR=t$site[kr[i]],Ac=t$site[ac[j]],distance=sqrt(cost[cbind(i,j)])),
       support=data.frame(chrom=t$chrom[1],KR=length(kr),Ac=length(ac),legal_edges=sum(allowed),
           no_candidate=sum(rowSums(allowed)==0),matched=length(i),total_cost=sum(cost[cbind(i,j)])))
}
# Outcomes are reported on all pairs. A zero response fails a strict
# positive or negative test but remains in its denominator.
pair_changes <- function(t,pairs) {
  left <- t[match(pairs$KR,t$site), ]
  right <- t[match(pairs$Ac,t$site), ]
  stopifnot(!anyDuplicated(pairs$KR),!anyDuplicated(pairs$Ac),all(left$flag_both & !right$flag_both),
            all(left$chrom==right$chrom),all(abs(left$start-right$start)>=1000))
  result <- list()
  fields <- c("P12T","P12H","adultT","adultH")
  for (field in c(fields,paste0(fields,"_check"))) {
    value <- left[[field]]-right[[field]]
    if (!endsWith(field,"_check")) stopifnot(max(abs(value))<=5.000001)
    result[[field]] <- value
    result[[paste0(field,"_abs")]] <- abs(value)
  }
  effects <- function(x) {
    a <- as.matrix(x[c("P12_F","P12_M")])
    b <- as.matrix(x[c("adult_F","adult_M")])
    list(P12=a,adult=b,interaction=b-a)
  }
  kr <- effects(left)
  ac <- effects(right)
  for (age in names(kr)) {
    arms <- list(KR=kr[[age]],Ac=ac[[age]],contrast=kr[[age]]-ac[[age]])
    for (arm in names(arms)) {
      key <- paste(age,arm,sep="_")
      result[[key]] <- rowMeans(arms[[arm]])
      result[[paste0(key,"_F")]] <- arms[[arm]][,1]
      result[[paste0(key,"_M")]] <- arms[[arm]][,2]
    }
  }
  # The average effect can satisfy a rule even if one sex fails it.
  for (threshold in c(0,5)) for (unit in c("average","both")) {
    k <- if (unit=="average") matrix(rowMeans(kr$adult)) else kr$adult
    a <- if (unit=="average") matrix(rowMeans(ac$adult)) else ac$adult
    for (direction in c("expected","reverse")) {
      sign <- if (direction=="expected") 1 else -1
      negative <- rowSums(sign*k< -threshold-1e-6)==ncol(k)
      positive <- rowSums(sign*a>threshold+1e-6)==ncol(a)
      lower <- rowSums(sign*(k-a)< -threshold-1e-6)==ncol(k)
      tests <- list(KR=negative,Ac=positive,joint=negative & positive,order=lower)
      result[paste("rate",unit,direction,threshold,names(tests),sep="_")] <- lapply(tests,as.integer)
    }
  }
  data.frame(result,chrom=left$chrom)
}
