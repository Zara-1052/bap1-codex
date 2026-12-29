# Rscript verification/external/check_85r0104.R
# The review used 2e-8 for cumulative sums of CG fractions, 1e-9
# for PC1 and pilot reconstructions and 1e-5 for the original tracks.
# Check the unrounded independent calculation more tightly, 1e-11,
# adding 5.01e-13 relative for the 13-significant-digit display.
source("verification/external/region_review.R")
tests <- reports <- list()
grid <- regional_data()
original <- read_parquet(local_object(file.path(old,"regional.parquet")))
signals <- read_review("activity")
values <- read_review("adult_changes")
pilot <- read_review("pilot_omission")
pairs <- saved("pilot_contrasts.tsv.gz")
tests$source <- compare_tables(captured("source_files"),file.path(tab,"source_files.tsv"),"external inputs")
tests$pilot <- compare_tables(pilot,captured("pilot_omission"),"pilot positions",NULL,
                  setdiff(names(pilot),c("chrom","start")),1e-11)
tests$panel <- compare_tables(pilot,read_parquet(file.path(tab,"pilot_omission.parquet")),
                  "earlier pilot mask",NULL,setdiff(names(pilot),c("chrom","start")),1e-11)
stopifnot(identical(values$valid,original$valid))
# Independent offset, condition and sex labels are checked in 85r01.
# Verify all 72 resulting outcome and control columns again by pool.
lib <- read_tsv("../investigations/acquisition/results/libraries.tsv")
target <- list()
for (sex in c("F","M","adult")) for (batch in 0:2) {
  i <- lib$offset[lib$stage=="adult" & lib$condition=="control" &
    (sex=="adult" | toupper(substr(lib$sex,1,1))==sex) & (batch==0L | lib$batch==batch)]
  stem <- if (batch==0L) sex else paste0(sex,batch)
  for (k in c("M","H","T","share")) {
    pool <- function(j) {
      signal <- function(f) as.matrix(original[paste0(f,j)])
      if (k=="share") return(rowMeans(100*signal("H")/(signal("H")+signal("M"))))
      rowMeans(signal(k))
    }
    target[[paste0(stem,"_",k,"_ctrl")]] <- pool(i)
    target[[paste(stem,k,sep="_")]] <- pool(i+4L)-pool(i)
  }
}
tests$outcomes <- compare_tables(values[names(target)],as.data.frame(target),"independent pool means",
                                  NULL,names(target),1e-10)
for (age in c("P13","adult")) for (type in c("change","meanpc")) {
  name <- paste(age,type,sep="_")
  title <- paste(age,if (type=="change") "ΔPC1" else "average PC1")
  reports[[title]] <- difference(title,signals[[name]],original[[name]],1e-9)
}
for (chem in c("emseq","wgbs")) for (ctx in c("CAC","CC")) {
  k <- paste(chem,ctx,sep="_")
  fields <- grep(paste0("^",k,"_delta_"),names(pairs),value=TRUE)
  stopifnot(length(fields)==4L)
  reports[[k]] <- difference(k,Reduce("+",pairs[fields])/4,original[[k]],1e-9)
}
recount <- saved("cac_recount.tsv")
extended <- saved("cac_extended.tsv")
fields <- setdiff(names(recount),c(regional_keys,"n_CAC_reference","deep_n"))
tests$direct <- compare_tables(recount,captured("cac_recount"),"CAC source means",NULL,fields,1e-11)
tests$reported <- compare_tables(recount,file.path(tab,"cac_recount.tsv"),"CAC text",NULL,fields,1e-11,5.01e-13)
ids <- read_review("cac_positions")
s <- data.frame(recount[c("chrom","start")],n=lengths(ids),digest=vapply(ids,function(p)
        digest::digest(writeBin(as.integer(p),raw(),size=4L,endian="little"),algo="sha256",serialize=FALSE),""))
tests$pos <- compare_tables(s,file.path(components,"cac_positions.tsv"),"oriented CAC coordinates")
for (k in c("emseq","wgbs","deep")) {
  title <- paste(k,"CAC directly from tracks")
  reports[[title]] <- difference(title,recount[[k]],recount[[paste0(k,"_reference")]],1e-5)
}
extra <- is.na(recount$wgbs)
stopifnot(sum(extra)==50L,all(is.finite(extended$wgbs)))
test <- difference("additional UCSC CAC tracks",extended$wgbs[extra],extended$wgbs_reference[extra],1e-5)
print(test)
write_precise(test,"verification/external/85r03_extended.tsv")

# The replay recorded all columns in pool order and chromosome order.
x <- read_review("cg_sums")
d <- read_npy(file.path(components,"direct_cg.npy"))
columns <- unlist(lapply(0:15,function(i) paste0(c("M","H","T"),i)))
stopifnot(identical(names(x)[-(1:4)],columns),identical(dim(d),c(nrow(x),length(columns))))
test <- difference("all unrounded cumulative sums",as.matrix(x[columns]),d,1e-11)
print(test)
for (chr in autosomes) {
  a <- x[x$chrom==chr, ]
  b <- original[original$chrom==chr, ]
  stopifnot(all(a[regional_keys]==b[regional_keys]))
  reports[[paste0(chr,"_n")]] <- difference(paste(chr,"common count"),a$exact_n,b$exact_n,0)
  reports[[chr]] <- difference(paste(chr,"library M,H,T"),as.matrix(a[columns]),as.matrix(b[columns]),2e-8)
}
details <- dplyr::bind_rows(reports)
write_precise(details,"verification/external/85r_external_checks.tsv")
external <- read.delim(file.path(tab,"external_checks.tsv"),encoding="UTF-8")
Encoding(details$field) <- "UTF-8"
tests$external <- compare_tables(details,external,"original diagnostics",NULL,
                                 "max_abs_difference",1e-11)
write_precise(test,"verification/external/85r02_cumulative.tsv")
# For the independent protein, RNA and PC1 contrasts check every
# value to the review threshold of 1e-10; report rank signs separately.
metrics <- setdiff(names(signals),regional_keys)
tests$signals <- compare_tables(signals,original[names(signals)],"all measurements",NULL,metrics,1e-10)
sig <- dplyr::bind_rows(lapply(metrics,function(k) {
  i <- which(sign(signals[[k]])!=sign(original[[k]]))
  data.frame(field=k,n=length(i),largest=max(c(0,abs(signals[[k]][i]),abs(original[[k]][i]))))
}))
print(sig[sig$n>0, ])
write_precise(sig,"verification/external/85r04_signs.tsv")
tests$eligibility <- compare_tables(saved("signal_support.tsv.gz")["eligible"],
                      data.frame(eligible=original$valid),"eligible")
stopifnot(sum(original$ncg)-sum(x$exact_n)==19)
release <- read_tsv(file.path(old,"release_check.tsv"))
tests$release <- compare_tables(saved("release_correlations.tsv")[c("field","r")],
                                     release[c("field","r")],"releases","field","r",1e-10)
save_comparison(do.call(rbind,tests),"verification/external/85r0104.tsv")
