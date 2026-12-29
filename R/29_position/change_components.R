# 29_position/change_components.R
# Compare fits differing in selected pairs and matching weights.
# Every triplet is an observed library value, its chromosome
# distribution and the positive denominator used in that draw.
source("29_position/scale_outcomes.R")
source("29_visibility/reference_models.R")
compare_positions <- function(start,end,old,new,chrom,draws,same) {
  average <- function(w,x) {
    mass <- as.vector(chromosome_totals(w,chrom,draws))
    stopifnot(sum(w)>0,min(mass)>0)
    observed <- as.numeric(crossprod(w,x))/sum(w)
    boot <- chromosome_totals(x*w,chrom,draws)/mass
    list(value=observed,boot=boot)
  }
  combine <- function(a,b,first,second) {
    list(value=first*a$value+second*b$value,boot=first*a$boot+second*b$boot)
  }
  base <- average(start,old)
  alternative <- average(end,new)
  difference <- combine(alternative,base,1,-1)
  # Average the change of positions over both weighting schemes.
  # The companion term changes weights at the average response.
  selection <- combine(average(end,new-old),average(start,new-old),.5,.5)
  weighting <- combine(average(end,new+old),average(start,new+old),.5,-.5)
  stopifnot(max(abs(selection$value+weighting$value-difference$value))<1e-8,
            max(abs(selection$boot+weighting$boot-difference$boot))<1e-8,
            all(old[same,]==new[same,]))
  result <- list(usual=base,alternative=alternative,difference=difference,
                selection_contribution=selection,weight_contribution=weighting)
  common <- (start+end)/2
  result$same_usual <- average(common*same,old)
  result$different_usual <- average(common*(!same),old)
  result$different_alternative <- average(common*(!same),new)
  result$different_difference <- average(common*(!same),new-old)
  stopifnot(max(abs(result$different_difference$value*sum(common[!same])-selection$value))<1e-9)
  result
}
