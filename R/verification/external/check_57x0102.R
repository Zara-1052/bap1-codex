# Rscript verification/external/check_57x0102.R
source("57_alternatives/adjacent_sites.R")
source("verification/external/em_review.R")
targets <- read_tsv(file.path(em_tables,"targets.tsv"))
prior <- read_tsv("../investigations/em_strands/results/sides_observed.tsv.gz")
old <- subset(prior,group=="gain" & method=="strong" & rule=="all3")
first <- c("pair","screen","sites","gap_change")
check <- list(compare_tables(targets[first],old[first],"strong EM screens",
               c("pair","screen"),"gap_change",1e-10))
keys <- c("group","minimum","separation","orientation")
pairs <- readRDS(file.path(em_tables,"local_pairs.rds"))
screen <- read_tsv(file.path(em_tables,"local_screens.tsv.gz"))
indices <- lapply(pairs,function(x) {x[,1:2] <- x[,1:2]-1L; x})
check$sites <- review_members("local",screen,keys,indices)
# Same signs, directional counts, anchors and windows. Accumulated
# products have units of points squared and allow 1e-8 absolute.
check <- c(check,review_tests("local","local",keys,
    c("adjacent_pairs","after_depth","directions","anchors","distinct_pairs","windows"),1e-8))

# Numerical exercise from the original study. Regenerate the same
# PCG64 stream and test the heterogeneous scaling identity in R.
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(44795L)
ch <- rep(1:19,each=100L)
p <- array_from_file(rng$uniform(.05,.95,size=reticulate::tuple(length(ch),2L,2L)))
a <- array_from_file(rng$dirichlet(c(2,3,4),size=length(ch)))
z <- p*a[,1]+a[,2]
d <- p[,1,1]-p[,1,2]
e <- z[,1,1]-z[,1,2]
b <- rowMeans(p[,1,])-rowMeans(p[,2,])
h <- rowMeans(z[,1,])-rowMeans(z[,2,])
same <- local_products(ch,abs(d),e*sign(d),abs(b),h*sign(b))
half <- local_products(ch,.8*abs(d),.4*abs(d),abs(b),abs(b))
stopifnot(max(abs(same[,"residual"]))<1e-13,
    max(abs(same[,"Mc_times_Cn"]/same[,"Cc_times_Mn"]-1))<1e-13,
    max(abs(half[,"Mc_times_Cn"]/half[,"Cc_times_Mn"]-.5))<1e-13)
cat("Both local scaling identities hold under all chromosome deletions\n")
save_comparison(do.call(rbind,check),"verification/external/57x0102.tsv")
