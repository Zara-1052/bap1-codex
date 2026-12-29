# Rscript verification/external/check_57op.R
source("verification/external/em_tests.R")
source("57_em/profile_similarity.R")
sites <- readRDS(file.path(em_tables,"partner_sites.rds"))
selection <- do.call(rbind,strsplit(names(sites)," ",fixed=TRUE))
identities <- data.frame(coverage=selection[,1],screen=selection[,2],group=selection[,3],
               sha=vapply(sites,function(i) em_hash(i-1L),""),row.names=NULL)
keys <- c("source","coverage","signal","group")
test <- c(keys,"model","form")
arms <- c(test,"x","y","adjust")
# Tables captured before the source's 12-digit export. Require exact
# positions, forms, omissions, missingness, flags and threshold decisions.
# Means allow 1e-9 points. Products include cancellation between means
# near 100 squared and use the study's 1e-7 absolute allowance. For
# inverse small norms also allow 1e-8 relative as in 57m.
checks <- list(em_membership(identities,"partners",c("coverage","screen","group")),
 em_test("partners_index","partners",c(test,"screen"),exact=c("row","n")),
 em_test("partners_means","partners",c(keys,"screen"),1e-9,0,c("batch","n"),partner_names),
 em_test("partners_flags","partners",arms),
 em_test("partners","partners",c(arms,"quantity"),1e-7,1e-8))
old <- read_npz(file.path(em_reference,"partners.npz"))
new <- readRDS(file.path(em_tables,"partners.rds"))
stopifnot(all(old$terms==partner_names),length(new)==dim(old$gram)[1])
full <- aperm(simplify2array(new),c(4,3,1,2))
stopifnot(identical(dim(full),dim(old$gram)))
checks$all <- compare_tables(data.frame(x=c(full)),data.frame(x=c(old$gram)),
                 "all partner matrix entries",numeric_fields="x",atol=1e-7)
cat(length(full),"full and omitted cross-products with",sum(is.na(full)),"unavailable\n")

# Independent direct fits for the original simulation, including the
# artificial motif identities and all three prescribed omissions. NumPy
# supplies only the PCG64 random number stream. No original draws survived.
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(10204L)
m <- 19380L
draw <- function(n,k) array_from_file(rng$normal(size=reticulate::tuple(n,k)))
x <- cbind(1,draw(m,6L))
word <- array_from_file(rng$integers(0L,4096L,m))
noise <- draw(m,8L)
y <- noise+x[,-1]%*%draw(6L,8L)
chrom <- rep(1:19,each=m/19)
test <- study_products(x,y,chrom,word,TRUE)
for (k in c(0L,3L,19L)) {
  use <- chrom!=k
  a <- y[use,]
  model <- lm.fit(x[use,],a)
  cell <- apply(a,2,function(u) ave(u,word[use]))
  centered <- function(t) sweep(t,2,colMeans(a))
  parts <- list(uncentered=a,centered=centered(a),score=centered(model$fitted.values),
           after_score=model$residuals,motif=centered(cell),after_motif=a-cell)
  for (part in names(parts)) {
    v <- parts[[part]]
    matrix <- project_studies(test$moments[[part]],TRUE)[,,1+k]
    male <- v[,2]-v[,1]
    female <- v[,4]-v[,3]
    young <- rowMeans(v[,5:6])
    old <- rowMeans(v[,7:8])
    direct <- c(mean(male*female),mean((male+female)/2*(old-young)),
                   mean(v[,7]*v[,8]+v[,5]*v[,6]-2*young*old))
    difference <- abs(direct-c(matrix[3,3],matrix[3,6],matrix[6,6]))
    if (max(difference)>1e-9) stop(part," omission ",k," ",max(difference))
    cat(part,k,"maximum direct error",max(difference),"\n")
  }
}
save_comparison(do.call(rbind,checks),"verification/external/57op.tsv")
