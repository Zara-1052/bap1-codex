# 69_age_transfer/recount_models.R
# The audit fits each measured channel, then forms contrasts of the
# coefficients. The primary calculation forms the contrasts at each site.
recount_effects <- c("Laas_P7","Laas_P21","evoC_P12","evoC_adult","Laas_age","evoC_age",
                     "age_difference","adult_mutant","adult_effect")
audit_fields <- c("T","M","H","untyped","M_minus_H")
audit_screens <- c("11","12","21","22")

# Each response column records a strand gap in percentage points.
# The P12 suffix and adult batch held out from the screen are 3-e and 3-a.
recount_responses <- function(laas,lab,method,screen,ids) {
  early <- 3L-as.integer(substr(screen,1L,1L))
  late <- 3L-as.integer(substr(screen,2L,2L))
  x <- cbind(laas[[method]]$gap[ids,],
             lab$gaps[[paste0("P12_control_",early)]][ids,],
             lab$gaps[[paste0("adult_control_",late)]][ids,],
             lab$gaps[[paste0("adult_mutant_",late)]][ids,])
  colnames(x)[5:13] <- paste(rep(c("P12","adult","mutant"),each=3),rep(c("T","M","H"),3),sep="_")
  stopifnot(all(is.finite(x)))
  x
}

# A raw oriented test gives each dyad one vote. For the slope use
# chromosome sums of cross-products with a second estimate from the
# part of A left after removing the other six design columns.
recount_coefficients <- function(chr,x,y,rule) {
  stopifnot(nrow(x)==length(chr),nrow(y)==length(chr),ncol(y)==13L)
  omitted <- c("full",paste0("chr",1:19))
  if (rule!="slope") {
    oriented <- sign(x[,"A"])*y
    sums <- matrix(0,19L,ncol(y))
    sums[sort(unique(chr)),] <- rowsum(oriented,chr)
    total <- colSums(oriented)
    n <- length(chr)-c(0L,tabulate(chr,nbins=19L))
    estimate <- rbind(total,-sweep(sums,2,total,"-"))/n
    dimnames(estimate) <- list(omitted,colnames(y))
    return(list(estimate=estimate,qr_error=NA_real_))
  }
  rows <- split(seq_along(chr),factor(chr,levels=1:19))
  combined <- cbind(x,y)
  parts <- lapply(rows,function(i) crossprod(x[i,,drop=FALSE],combined[i,,drop=FALSE]))
  full <- Reduce("+",parts)
  blocks <- c(list(full),lapply(parts,function(m) full-m))
  estimate <- t(vapply(blocks,function(b) {
    xx <- b[,1:7]
    if (kappa(xx,exact=TRUE)>=1e4) stop("Ill-conditioned channel model")
    solve(xx,b[,-(1:7)])["A",]
  },numeric(ncol(y))))
  dimnames(estimate) <- list(omitted,colnames(y))
  residual <- qr.resid(qr(x[,colnames(x)!="A"]),x[,"A"])
  direct <- as.numeric(crossprod(residual,y))/sum(residual^2)
  err <- max(abs(direct-estimate[1,]))
  stopifnot(err<1e-8)
  list(estimate=estimate,qr_error=err)
}

# A change in the OxBS coefficient moves the external M minus H term
# twice. In evoC, reconstruct the small untyped fraction separately.
coefficient_contrasts <- function(b) {
  bs_forms <- function(age) {
    total <- b[,paste0(age,"_BS")]
    ox <- b[,paste0(age,"_OxBS")]
    cbind(T=total,M=ox,H=total-ox,untyped=0,M_minus_H=2*ox-total)
  }
  lab_forms <- function(group) {
    total <- b[,paste0(group,"_T")]
    m <- b[,paste0(group,"_M")]
    h <- b[,paste0(group,"_H")]
    cbind(T=total,M=m,H=h,untyped=total-m-h,M_minus_H=m-h)
  }
  p7 <- bs_forms("P7")
  p21 <- bs_forms("P21")
  p12 <- lab_forms("P12")
  adult <- lab_forms("adult")
  mutant <- lab_forms("mutant")
  values <- list(Laas_P7=p7,Laas_P21=p21,evoC_P12=p12,evoC_adult=adult,adult_mutant=mutant,
                 Laas_age=p21-p7,evoC_age=adult-p12,age_difference=(p21-p7)-(adult-p12),
                 adult_effect=mutant-adult)
  stopifnot(identical(colnames(p7),audit_fields),setequal(names(values),recount_effects))
  values
}

# Preserve the original audit's order, including the adult mutant
# before the derived age contrasts. Average screens within each omission.
recount_intervals <- function(parts) {
  stopifnot(identical(names(parts),audit_screens))
  blocks <- lapply(parts,function(x) do.call(cbind,x))
  average <- Reduce("+",blocks)/4
  omitted <- average[-1,]
  se <- sqrt(18/19*colSums(sweep(omitted,2L,colMeans(omitted))^2))
  half <- qt(.975,18)*se
  value <- average[1,]
  screens <- vapply(blocks,function(m) m[1,],numeric(ncol(average)))
  colnames(screens) <- paste0("s",audit_screens)
  data.frame(effect=rep(names(parts[[1]]),each=5L),field=colnames(average),
             estimate=value,lo=value-half,hi=value+half,screens,row.names=NULL)
}
