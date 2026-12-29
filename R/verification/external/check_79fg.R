# Rscript verification/external/check_79fg.R
# Membership and individual transferred weights must be exact. QR and
# SVD differ in floating-order arithmetic. Bound slopes, weighted sums
# and omissions by 1e-10, ESS within 5e-13 relative and printed 12-digit
# summaries within 5.1e-12 relative. Recount max error is on the 11-digit
# 55b export. Allow 2e-12 for different summation orders for this field.
source("verification/core/compare.R")
source("79_same_sites/transfer_weights.R")
data.table::setDTthreads(1L)
replay <- "verification/external/iterations/79"
old <- "../reviews/audit_primary"
read_here <- function(name) read_tsv(file.path(same_tables,paste0(name,".tsv")))
capture <- function(name) read_parquet(file.path(replay,paste0(name,".parquet")))
tests <- list()
member <- readRDS(file.path(same_tables,"transferred.rds"))
ref <- capture("transferred")
fields <- c("mode","arm","label","screen","pair")
tests$member <- compare_tables(member,ref,"transferred",c(fields,"panel_index"))
profiles <- readRDS(file.path(same_tables,"omissions.rds"))
omitted <- dplyr::bind_rows(lapply(names(profiles),function(job) {
  fits <- profiles[[job]]
  dplyr::bind_rows(lapply(names(fits),function(key) {
    id <- strsplit(key," ",fixed=TRUE)[[1]]
    if (id[2]=="KR_minus_Ac") return(NULL)
    data.frame(mode=id[1],arm=id[2],label=id[3],screen=substr(job,1,2),
               pair=paste0(substr(job,3,3),3L-as.integer(substr(job,2,2))),
               omit=0:19,fits[[key]],row.names=NULL)
  }))
}))
ids <- c(fields,"omit")
tests$omit <- compare_tables(omitted,capture("omissions"),"omissions",ids,setdiff(names(omitted),ids),1e-10)
id <- c("mode","model","early","adult","test_sex")
for (name in c("balance","recount","assignments","transfer")) {
  x <- read_here(name)
  original <- capture(name)
  printed <- read_tsv(file.path(old,paste0(name,".tsv")))
  keys <- switch(name,balance=c(id,"endpoint"),recount=id,assignments=fields,
                 transfer=c("mode","arm","label","item"))
  discrete <- c("KR_n","Ac_n","prediction_bins","sites","windows","original_windows")
  continuous <- setdiff(names(x),c(keys,discrete))
  stopifnot(!anyDuplicated(x[keys]),nrow(x)==nrow(original))
  tests[[name]] <- compare_tables(x,original,name,keys,continuous,1e-10,5e-13)
  tests[[paste(name,"printed")]] <- compare_tables(x,printed,paste(name,"printed"),
                                                   keys,continuous,1e-10,5.1e-12)
  if (name=="recount") {
    stopifnot(identical(do.call(paste,x[keys]),do.call(paste,original[keys])))
    cat("Max discrepancy mismatch",max(abs(x$max_discrepancy-original$max_discrepancy)),"\n")
    stopifnot(max(abs(x$max_discrepancy-original$max_discrepancy))<=2e-12)
  }
}
# Every aggregate can be reconstructed by averaging the two appearances
# of each pair. Keep P12 controls grouped by adult comparison as reported.
s <- read_here("transfer")
a <- read_here("assignments")
rates <- read_tsv("58_evoc/tables/rates.tsv.gz")
for (mode in c("raw","core","common")) for (label in c("all","strong")) {
  arm_values <- list()
  for (arm in c("KR","Ac","KR_minus_Ac")) {
    u <- s[s$mode==mode & s$label==label & s$arm==arm, ]
    result <- as.matrix(u[c("value",same_pairs)])
    rownames(result) <- u$item
    if (arm=="KR_minus_Ac") {
      stopifnot(max(abs(result-(arm_values$KR-arm_values$Ac)))<1e-10)
      next
    }
    arm_values[[arm]] <- result
    d <- a[a$mode==mode & a$label==label & a$arm==arm, ]
    stopifnot(nrow(d)==8,all(table(d$pair)==2))
    every <- t(rowsum(as.matrix(d[u$item]),d$pair)[same_pairs, ])/2
    stopifnot(max(abs(every-result[,same_pairs]))<1e-10)
    if (label=="all" && mode=="core") {
      stopifnot(all(result[c("T_d_slope","EM_d_slope"), ]<0),
                all(result[c("T_d_mean","EM_d_mean"), ]*(if (arm=="Ac") 1 else -1)>0))
    }
    if (label=="strong") for (field in c("T","M","H","EM")) {
      y <- as.matrix(d[paste0(field,"_d_",c("fav","other","mean","gap"))])
      stopifnot(max(abs(y[,1]-y[,2]-y[,4]))<1e-10,max(abs((y[,1]+y[,2])/2-y[,3]))<1e-10)
      if (mode=="raw") {
        group <- if (arm=="KR") "gain_KR" else "gain_Aclow"
        v <- rates[rates$group==group & rates$chemical==field & rates$rule=="joint1" &
             rates$effect=="adult" & rates$method=="strong", ]
        z <- u[match(paste0(field,"_d_",sub("favored","fav",v$side)),u$item), ]
        keep <- c("value","lo","hi",same_pairs)
        stopifnot(nrow(v)==4L,max(abs(as.matrix(v[keep])-as.matrix(z[keep])))<1e-9)
      }
    }
  }
}
save_comparison(do.call(rbind,tests),"verification/external/79fg.tsv")
