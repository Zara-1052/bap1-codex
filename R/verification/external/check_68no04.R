# Rscript verification/external/check_68no04.R
# Match counts and signs exactly. Rates, effective sizes and limits
# were serialized to 10 significant digits. Allow 1e-9 at zero for
# accumulation order, plus half a last decimal place.
source("verification/external/nano_compare.R")
source("68_orientation/oriented_rates.R")
keys <- c("sample","split","method","subset")
file <- "balance_direct.tsv"
x <- read_tsv(file.path(orientation_tables,file))
b <- read_tsv(file.path(orientation_tables,"balance_bounds.tsv"))
counts <- c("base","n","tiles","motifs","target_weight",grep("_n$",names(x),value=TRUE))
checks <- list(compare_nano(orientation_tables,file,c(keys,"arm"),
    setdiff(names(x),c(keys,"arm",counts)),1e-9,5.1e-10),
    compare_nano(orientation_tables,"balance_bounds.tsv",keys,setdiff(names(b),keys),1e-9,5.1e-10))
stopifnot(all(with(x,T_gt_n+T_lt_n+T_eq_n==n & H_gt_n+H_lt_n+H_eq_n==n)),
     max(abs(x$T_gap-x$M_gap-x$H_gap))<1e-9,all(with(b,fails_free_min<=fails_common_min &
         fails_free_max>=fails_common_max & all_excluded_free_min<=all_excluded_common_min &
         all_excluded_free_max>=all_excluded_common_max)))
# Compare the weighted site implementation with the chromosome fit.
a <- read_tsv(file.path(orientation_tables,"balance_omissions.tsv.gz"))
a <- subset(a,omit==0 & panel=="reserved")
parts <- list()
for (i in which(x$method!="strict")) {
  row <- x[i,]
  hit <- which(a$sample==row$sample & a$split==row$split & a$method==row$method & a$arm==row$arm)
  stopifnot(length(hit)==1L)
  metrics <- c("T","H","M","fail","n")
  direct <- unlist(row[c("T_gap","H_gap","M_gap","fail_gap","target_weight")],use.names=FALSE)
  fit <- unlist(a[hit,paste(row$subset,metrics,sep="_")],use.names=FALSE)
  parts[[i]] <- data.frame(row[rep(1,5),c(keys,"arm")],metric=metrics,direct,fit,
                             difference=direct-fit,row.names=NULL)
}
records <- dplyr::bind_rows(parts)
write_precise(records,"verification/external/68no04_agreement.tsv")
stopifnot(max(abs(records$difference))<1e-8)
all <- read_tsv(file.path(orientation_tables,"orientation_balance.tsv.gz"))
summary <- subset(all,panel=="reserved" & sample=="mice" & arm=="gain_minus_loss")
for (s in split(b,interaction(b$subset,b$method,drop=TRUE))) {
  stopifnot(nrow(s)==8L)
  if (s$method[1]=="strict") next
  ref <- summary[summary$method==s$method[1],]
  names <- paste(s$subset[1],c("min_gap","max_gap","T"),sep="_")
  stopifnot(max(abs(colMeans(s[c("fails_free_min","fails_free_max","gap")])-
         ref$value[match(names,ref$metric)]))<1e-8)
}
# Evaluate all row weights for the illustrated CBM2 screen.
example <- read_tsv(file.path(orientation_tables,"example_assignment.tsv.gz"))
assigned <- read_tsv(file.path(orientation_tables,"direct_sites.tsv.gz"))
d <- tail_sites()
idx <- assigned$site
where <- match(d$chrom[idx]*1e9+d$pos[idx],example$chr*1e9+example$pos)
stopifnot(!anyNA(where),!anyDuplicated(where),
          all(assigned$weight==example$weight[where]),all(assigned$arm==example$arm[where]),
          all(assigned$word+4096*(assigned$binT*10+assigned$binH)==example$cell[where]))
cat(nrow(records),"measurement comparisons,",length(idx),"original site weights\n")
save_comparison(do.call(rbind,checks),"verification/external/68no04.tsv")
