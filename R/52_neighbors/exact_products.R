# 52_neighbors/exact_products.R
# Four adult contrasts in F1, F2, M1, M2 order. The second product
# crosses adult batches. The third excludes the same library from
# each within-genotype pair, using all 12 remaining ordered choices.
sum_four <- function(x) x[,1]+x[,2]+x[,3]+x[,4]
shifts <- function(m,h) {
  dm <- m[,5:8]-m[,1:4]
  dh <- h[,5:8]-h[,1:4]
  shared <- (sum_four(dm)/4)*(sum_four(dh)/4)
  cross <- ((dm[,1]+dm[,3])*(dh[,2]+dh[,4])+(dm[,2]+dm[,4])*(dh[,1]+dh[,3]))/8
  different <- function(i) {
    a <- m[,i]
    b <- h[,i]
    (sum_four(a)*sum_four(b)-sum_four(a*b))/12
  }
  combined <- different(1:4)+different(5:8)
  both <- (sum_four(m[,1:4])*sum_four(h[,5:8])+sum_four(h[,1:4])*sum_four(m[,5:8]))/16
  list(shared=shared,cross=cross,distinct=combined-both)
}

# Build the per-dyad columns on the adult grid before changing the
# depth rule. M and H denote mutually exclusive calls. Unlike 51, S
# is all modified calls and Z is the fraction with unresolved type.
at_dyad <- function(counts,n,old) {
  m <- 100*counts[,,1]/n
  h <- 100*counts[,,2]/n
  s <- 100*counts[,,3]/n
  stopifnot(all(is.finite(m)),max(m+h-s)<1e-7)
  pool_fields <- function(x,label) setNames(as.list(as.data.frame(x)),paste0(label,0:7))
  fields <- c(pool_fields(m,"M"),pool_fields(h,"H"),pool_fields(s,"S"),pool_fields(s-m-h,"Z"),
              pool_fields(n,"N"),shifts(m,h))

  # Shared reads induce a negative sampling covariance. The original
  # counterterm divides by n-1 only at depth >=2. The zero placeholders
  # below are suppressed from all outputs with a weaker depth rule.
  term <- m*h/pmax(n-1,1)
  term[n<=1] <- 0
  fields$counterterm <- Reduce("+",as.data.frame(term))/16
  fields$corrected <- fields$shared+fields$counterterm
  fields$any_low <- as.integer(rowSums(n<=1)>0)

  # The earlier fraction product is valid only on the intersection.
  # Use its original missing code (-1 in thousandths) in the transient
  # array to retain the historical accumulation order. Never report
  # a value containing that code.
  fields$any_old_missing <- as.integer(rowSums(is.na(old),dims=1)>0)
  old[is.na(old)] <- -1L
  old_m <- old[,,1]/10
  old_h <- old[,,2]/10
  previous <- shifts(old_m,old_h)
  fields$old_shared <- previous$shared
  fields$old_cross <- previous$cross
  fields$old_M <- (sum_four(old_m[,5:8])-sum_four(old_m[,1:4]))/4
  fields$old_H <- (sum_four(old_h[,5:8])-sum_four(old_h[,1:4]))/4

  # HM is control M times mutant H, exactly the historical column
  # convention. U here is the directly observed unmodified complement.
  M0 <- sum_four(m[,1:4])/4
  M1 <- sum_four(m[,5:8])/4
  H0 <- sum_four(h[,1:4])/4
  H1 <- sum_four(h[,5:8])/4
  U0 <- sum_four(100-s[,1:4])/4
  U1 <- sum_four(100-s[,5:8])/4
  fields <- c(fields,list(HM=M0*H1,MH=M1*H0,HU=U0*H1,UH=U1*H0,SU=U0*(100-U1),US=U1*(100-U0)))
  # Additional integer counts supply read-weighted sensitivity estimates.
  c(fields,pool_fields(counts[,,1],"count_M"),pool_fields(counts[,,2],"count_H"),
           pool_fields(counts[,,3],"count_S"))
}

# Preserve locus eligibility jointly for the two windows. A body
# requires at least 20 CpGs. A center and flank each need one.
panel_bounds <- function(pos,t) {
  if ("ncg" %in% names(t)) {
    body <- site_bounds(pos,t$start,t$end)
    return(list(body=data.frame(id=t$id,a=body$left,b=body$right,i=0L,j=0L,n=body$n,keep=body$n>=20)))
  }
  core <- site_bounds(pos,t$center-200,t$center+201)
  outer <- site_bounds(pos,t$center-2000,t$center+2001)
  inner <- site_bounds(pos,t$center-500,t$center+501)
  flank <- outer$n-inner$n
  keep <- core$n>=1 & flank>=1
  list(core=data.frame(id=t$id,a=core$left,b=core$right,i=0L,j=0L,n=core$n,keep),
       flank=data.frame(id=t$id,a=outer$left,b=outer$right,i=inner$left,j=inner$right,n=flank,keep))
}

# Sum in small column groups to bound memory. The sequential binary64
# addition matches the earlier prefix array, including cancellation
# at nearly equal endpoints near the end of a chromosome.
window_totals <- function(fields,sites,bounds,np) {
  out <- matrix(0,nrow(bounds),length(fields),dimnames=list(NULL,names(fields)))
  for (j in seq(1,length(fields),by=8)) {
    index <- j:min(j+7L,length(fields))
    block <- do.call(cbind,lapply(fields[index],function(v) v[sites]))
    prefix <- rbind(0,array_from_file(np$cumsum(block,axis=0L,dtype="float64")))
    value <- prefix[bounds$b+1L,,drop=FALSE]-prefix[bounds$a+1L,,drop=FALSE]
    subtract <- bounds$j>bounds$i
    value[subtract,] <- value[subtract,,drop=FALSE]-
            (prefix[bounds$j[subtract]+1L,,drop=FALSE]-prefix[bounds$i[subtract]+1L,,drop=FALSE])
    out[,index] <- value
  }
  out
}
