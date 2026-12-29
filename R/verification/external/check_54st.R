# Rscript verification/external/check_54st.R
# The review exported estimates at 9 significant digits. Combine
# the 5e-9 relative rounding allowance with 1e-9 absolute to allow
# weighted sums, QR versus SVD adjustment, and near-zero centered means.
# Preserve quartiles, words, site and family counts and all signs.
source("verification/core/compare.R")
data.table::setDTthreads(1L)
root <- "54_tissue/review"
review <- "../reviews/gu_critique"
keys <- list(context_fits=c("panel","k","mask","quantity"),strand_fits=c("run","geno","material","k","mask"),
     genotype_bins=c("panel","geno","material","bin"),sixmers=c("word","panel"),
     within=c("panel","measurement","mask","geno","run"),within_words=c("panel","measurement","mask","geno","run","six","eight"))
numbers <- list(context_fits=c("r","b","partial_r","partial_b"),strand_fits=c("r","b","partial_r","partial_b"),
   genotype_bins=c("spike","wt","ko","delta","pair_min","pair_max"),sixmers=c("whole","sorted","puc","TM","gap"),
   within=c("b","r","min_omit","max_omit"),within_words=c("spike","genome","spike_center","genome_center"))
checks <- list()
signs <- list()
ranks <- read_tsv(file.path(root,"quartiles.tsv"))
checks$ranks <- compare_tables(subset(ranks,tag %in% c("quarter","heldout")),
 "verification/external/54r_replay/quartiles.tsv","ranks",c("tag","geno","six"),"recovery",1e-12)
for (tag in c("quarter","heldout","late","final")) {
  archived <- tag %in% c("quarter","heldout")
  path <- if (archived) root else file.path(root,"extensions")
  source <- if (archived) review else "verification/external/54st_replay"
  for (name in names(keys)) {
    id <- paste(name,tag,sep="_")
    file <- paste0(id,".tsv",if (name=="within_words") ".gz" else "")
    x <- read_tsv(file.path(path,file))
    y <- read_tsv(file.path(source,file))
    key <- keys[[name]]
    stopifnot(!anyDuplicated(x[key]),!anyDuplicated(y[key]))
    checks[[id]] <- compare_tables(x,y,id,key,numbers[[name]],1e-9,5.1e-9)
    both <- merge(x,y,by=key)
    stopifnot(nrow(both)==nrow(y))
    for (k in numbers[[name]]) {
      a <- both[[paste0(k,".x")]]
      b <- both[[paste0(k,".y")]]
      i <- which(sign(a)!=sign(b))
      if (length(i)) signs[[paste(id,k)]] <- data.frame(table=id,field=k,actual=a[i],expected=b[i],
                                row=apply(both[i,key,drop=FALSE],1,paste,collapse="|"))
    }
  }
}
if (length(signs)) {
  z <- do.call(rbind,signs)
  data.table::fwrite(z,"verification/external/54st_zero.tsv",sep="\t")
  print(head(z))
  stopifnot(max(abs(z$actual),abs(z$expected))<1e-9)
}
save_comparison(do.call(rbind,checks),"verification/external/54st.tsv")
