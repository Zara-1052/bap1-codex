# 54_biochemical_review/historical/section_54b07h_rounded_margins.R
# Why did some hypothetical allocations have slightly negative cells?
# Unit    One cell at either extreme of binary strand discordance.
# Inputs  54b07 screen means before rounding.
# Outputs historical/feasibility.tsv, hypothetical.tsv and rounded_margins.tsv.
# From research/R in mariner_env run this historical comparison only
# Rscript 54_biochemical_review/historical/section_54b07h_rounded_margins.R

suppressPackageStartupMessages(library(dplyr))
source("54_biochemical_review/strand_margins.R")
out <- "54_biochemical_review/historical"
screen <- read.delim("54_biochemical_review/tables/evoc_screens.tsv")
readouts <- c("T","M","H","untyped")

# 1. Recreate the 12-significant-digit export consumed by the review.
# Add the eight entries in assignment order with a compensation term,
# matching the group means before the marginal constraints were imposed.
group_mean <- function(x) {
  total <- compensation <- 0
  for (value in as.numeric(sprintf("%.12g",x))) {
    part <- value-compensation
    added <- total+part
    compensation <- (added-total)-part
    total <- added
  }
  total/length(x)
}
margin <- screen %>% group_by(group,rule,state,chemical) %>%
  summarise(favored=group_mean(favored),other=group_mean(other),
            n_min=min(sites),n_max=max(sites),.groups="drop")
print(filter(margin,group=="gain",rule=="all1",state=="adult_ctrl"))
write_precise(margin,file.path(out,"rounded_margins.tsv"))

# 2. Common modification used the reported total. For the three
# component cells the review recomputed it from M + H + untyped.
# Their tiny disagreement can assign a negative mass to a structural zero.
historical_table <- function(p,together) {
  a <- p[2:4,"favored"]
  b <- p[2:4,"other"]
  f <- a[1]+a[2]+a[3]
  o <- b[1]+b[2]+b[3]
  states <- c("C","M","H","untyped")
  joint <- matrix(0,4,4,dimnames=list(favored=states,other=states))
  joint[1,1] <- 100-f-o+together
  joint[2:4,1] <- a*(f-together)/f
  joint[1,2:4] <- b*(o-together)/o
  joint[2:4,2:4] <- outer(a/f,b/o)*together
  stopifnot(min(joint)>-1e-8,
            max(abs(rowSums(joint)-c(100-p[1,1],a)))<1e-8,
            max(abs(colSums(joint)-c(100-p[1,2],b)))<1e-8)
  joint
}

# 3. These outputs are solely for comparison with the archived arithmetic.
# Use 54b07 for nonnegative examples on the original full-precision margins.
sets <- split(margin,interaction(margin$group,margin$rule,margin$state,drop=TRUE))
examples <- limits <- list()
for (d in sets) {
  tag <- d[1,c("group","rule","state")]
  p <- as.matrix(d[match(readouts,d$chemical),c("favored","other")])
  rownames(p) <- readouts
  limits[[length(limits)+1L]] <- data.frame(tag,n_min=min(d$n_min),n_max=max(d$n_max),
                                            discordance_bounds(p))
  overlap <- c(low=min(p["T",]),high=max(0,p[1,1]+p[1,2]-100))
  for (extreme in names(overlap)) {
    joint <- historical_table(p,overlap[[extreme]])
    cells <- as.data.frame(as.table(joint),stringsAsFactors=FALSE,responseName="possible_percent")
    examples[[length(examples)+1L]] <- data.frame(tag[rep(1,16L),],
                                      binary_discordance=extreme,cells)
  }
}
results <- bind_rows(examples)
print(table(results$binary_discordance,sign(results$possible_percent)))
print(results[which.min(results$possible_percent),])
write_precise(bind_rows(limits),file.path(out,"feasibility.tsv"))
write_precise(results,file.path(out,"hypothetical.tsv"))
cat("Saved historical allocations in",out,"\n")
