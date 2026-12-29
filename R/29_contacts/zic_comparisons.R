# 29_contacts/zic_comparisons.R
# Paired local measurements within each library, followed by
# independent mutant and control groups.
source("29_contacts/zic_estimates.R")
region_comparisons <- data.table(left=c("P7_90698","P7_91130","P7_90827","P7_91548",
       "ABC_90693_2000","Gm29478_2000","Gm28703_2000","Zic4_alt_2000"),right="P7_91957")
summit_comparisons <- data.table(left=c("ub_295","ub_1912","ub_2858","ub_1912"),
                                 right=c("ub_223","ub_223","ub_223","ub_295"))
# Observations are differences of the two sites in a single library.
# Use the batch-adjusted coefficient, standard error and residual df
# when the assay has several batches or sex groups.
site_change <- function(score,groups) {
  estimate <- group_change(score,groups$condition,groups$block)
  data.table(n=length(score),ctrl=estimate$ctrl,mut=estimate$mut,effect=estimate$effect,
             low=estimate$low,high=estimate$high,se=estimate$se,df=estimate$df)
}
# Transform each site separately. The native ratio has no offset,
# so the contrast exists only if both sites are positive in every library.
mark_pair <- function(two_sites,roster,allow_ratio) {
  heights <- as.matrix(two_sites[,roster$track,with=FALSE])
  a <- heights[1,]
  b <- heights[2,]
  values <- list(log1p=log2(1+a)-log2(1+b),native=a-b)
  if (allow_ratio && min(heights)>0) values$ratio <- log2(a/b)
  rbindlist(lapply(values,site_change,groups=roster),idcol="scale")
}
summarize_pair <- function(data,left,right,summit=FALSE) {
  two <- data[match(c(left,right),region)]
  stopifnot(identical(two$region,c(left,right)))
  assays <- unique(primary[,.(mark,stage)])[order(mark,stage)]
  results <- list()
  for (i in seq_len(nrow(assays))) {
    age <- assays$stage[i]
    antibody <- assays$mark[i]
    group <- primary[mark==antibody & stage==age]
    group[,block:=batch]
    tests <- mark_pair(two,group,allow_ratio=summit)
    results[[i]] <- cbind(stage=age,mark=antibody,tests)
  }
  for (age in c("P12","adult")) {
    group <- pools[stage==age]
    fractions <- pool_rates(two,group)
    m <- fractions$mc[1,]-fractions$mc[2,]
    h <- fractions$hmc[1,]-fractions$hmc[2,]
    values <- list(mc=m,hmc=h,sum=m+h)
    if (!summit) names(values)[3] <- "total"
    tests <- rbindlist(lapply(values,site_change,groups=group),idcol="mark")
    results[[age]] <- cbind(stage=age,tests[,.(mark)],scale="fraction",tests[,!"mark"])
  }
  cbind(left=left,right=right,rbindlist(results))
}
