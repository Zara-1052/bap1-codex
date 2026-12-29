# Rscript verification/external/check_85r06.R
# Rebuild all 139 portable checks from 80 and 85r outputs. Keep
# the source 1e-10 bound, exact coverage and class decisions.
suppressPackageStartupMessages(library(dplyr))
source("verification/external/region_review.R")
data.table::setDTthreads(1L)
ref <- function(name) read_tsv(file.path(discord_tables,name))
tests <- details <- list()
add <- function(key,a,b,tol=1e-10) {
  d <- difference(key,a,b,tol)
  names(d) <- c("quantity","values","missing","max_abs_error","tolerance")
  details[[key]] <<- d
}
x <- regional_data()
signals <- read_review("activity")
support <- saved("signal_support.tsv.gz")
add("eligible bins",support$eligible,x$valid,0)
weights <- saved("date_weights.tsv")
for (field in sort(unique(weights$label),method="radix")) {
  d <- weights[weights$label==field, ]
  add(paste(field,"weights"),tapply(d$weight,d$gt,sum),c(1,1))
  for (measure in c("raw","level")) {
    name <- paste(field,measure,sep="_")
    add(paste(field,if (measure=="raw") "response" else "level"),signals[[name]],x[[name]])
  }
}
add("nuclear RNA change",signals$cov_change,x$cov_change)
add("nuclear RNA average",signals$cov_mean,x$cov_mean)
a <- saved("release_correlations.tsv")
b <- ref("release_check.tsv")
for (i in seq_len(nrow(a))) add(paste(sub("_"," ",a$field[i]),"release"),a$r[i],b$r[match(a$field[i],b$field)])
map <- saved("map_members.tsv.gz")
stopifnot(all(map$chrom==x$chrom[x$valid]),all(map$start==x$start[x$valid]),sum(map$use)==84410L)
add("map availability",map$available,x$map_ok[x$valid],0)
add("Opus mean by date",map$ub_check,map$ub_map)
rho <- saved("correlations.tsv")
ids <- c("unit","predictor","outcome")
tests$rho <- compare_tables(rho,captured("correlations"),"correlations",ids,c("rho","reference"),1e-10)
tests$text <- compare_tables(rho,file.path(tab,"correlations.tsv"),"printed correlations",ids,c("rho","reference"),1e-10)
add("map and bin rho",rho$rho,rho$reference)
fifths <- saved("activity_fifths.tsv")
base <- filter(ref("map_fifths.tsv"),predictor=="ub_map")
for (i in seq_len(nrow(fifths))) {
  a <- fifths[i, ]
  b <- base[base$fifth==a$fifth & base$field==a$field, ]
  cols <- c("n_units","avg","negative","positive")
  stopifnot(nrow(b)==1L,all(a[cols[-2]]==b[cols[-2]]))
  add(paste("fifth",a$fifth,a$field),unlist(a[cols]),unlist(b[cols]))
}
hubs <- saved("hub_means.tsv")
reference <- subset(ref("contact_dna.tsv"),panel=="hub")
for (k in hubs$field) {
  fields <- c("n","mean","genome_lo","genome_hi","positive")
  a <- hubs[hubs$field==k,fields]
  b <- reference[reference$field==k,fields]
  stopifnot(a$n==b$n,a$positive==b$positive)
  add(paste(k,"strong regions"),unlist(a),unlist(b))
}
# Score the sum of squared errors after omitting each chromosome's
# contribution. Fixed centering, per-chromosome wins and 19 distinct
# terms in each comparison must be recovered.
for (type in c("tree","linear","disjoint")) {
  disjoint <- type=="disjoint"
  read_data <- if (disjoint) saved else ref
  a <- read_data(paste0(type,"_blocks.tsv.gz"))
  b <- read_data(paste0(type,if (disjoint) "_predictions.tsv" else "_results.tsv"))
  key <- c("comparison","outcome","cohort",if (disjoint) "setting" else c("mode","method"))
  stopifnot(!anyDuplicated(a[c(key,"chrom")]),!anyDuplicated(b[key]))
  y <- a %>% group_by(across(all_of(key))) %>%
    mutate(s0=sum(without_sse),s1=sum(with_sse),den=sum(sst),
           omit=(s0-s1-without_sse+with_sse)/(den-sst)) %>%
    summarise(blocks=n(),before=1-first(s0)/first(den),after=1-first(s1)/first(den),
              delta=after-before,better=sum(without_sse>with_sse),
              half=2.100922*sqrt(18*mean((omit-mean(omit))^2)),
              genome_lo=delta-half,genome_hi=delta+half,.groups="drop")
  j <- match(do.call(paste,y[key]),do.call(paste,b[key]))
  stopifnot(all(y$blocks==19L),!anyNA(j),nrow(y)==nrow(b),all(y$better==b$better[j]))
  fields <- c("before","after","delta","better","genome_lo","genome_hi")
  add(paste(type,"19-chromosome summaries"),as.matrix(y[fields]),as.matrix(b[j,fields]))
  cat(type,nrow(y),"reconstructed rows\n")
}
result <- bind_rows(details)
write_precise(result,"verification/external/85r_portable_checks.tsv")
tests$diagnostics <- compare_tables(result,file.path(tab,"portable_checks.tsv"),"checks","quantity",
                                     "max_abs_error",1e-10)
save_comparison(do.call(rbind,tests),"verification/external/85r06.tsv")
