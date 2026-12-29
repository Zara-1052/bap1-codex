# Rscript verification/external/check_49d.R
# The independent prior validation used 1e-8 points. Enforce that
# absolute bound with 13-digit rounding. Exact sites and support.
# Check the directions and interval classifications, including small
# differences between estimation methods.
source("verification/core/compare.R")
source("shared/precision.R")
source("49_four_dna/paired_profiles.R")
ref <- "../investigations/four_dna/results"
tables <- Sys.getenv("BAP1_MATCHED_DIR","49_four_dna/tables")
data.table::setDTthreads(1L)
key <- c("analysis","method")
result <- c(key,"band","contrast","stage","form")
membership <- c(key,"train","arm")
keys <- list(effects=result,subset_effects=result,paired=result,pools=c(key,"band","arm","sample"),
        support=membership,subset_support=membership)
ev <- list()
for (tag in names(keys)) {
  file <- paste0(tag,if (tag %in% c("effects","pools")) ".tsv.gz" else ".tsv")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  id <- keys[[tag]]
  stopifnot(!anyDuplicated(x[id]),!anyDuplicated(y[id]))
  exact <- c(id,"sites","typed","positive","offset","window","tile","flank","distant_body","gene")
  decimal <- setdiff(names(y),exact)
  for (field in intersect(decimal,c("value","chr_lo","chr_hi","pool_lo","pool_hi","f1","f2","m1","m2","b1","b2"))) {
    x[[paste0(field,"_sign")]] <- sign(x[[field]])
    y[[paste0(field,"_sign")]] <- sign(y[[field]])
  }
  ev[[tag]] <- compare_tables(x,y,tag,id,decimal,atol=1e-8,rtol=5.1e-13)
}
# Trace the earlier indexing mistake to both the full and restricted
# comparisons. Recompute the restricted estimates with the wrong weights.
first <- Sys.getenv("BAP1_FIRST_FITS","verification/dna/iterations/49c_wrong_index/fits")
released <- read_tsv(file.path(tables,"effects.tsv.gz"))
impact <- list()
for (case in c("main","genes","sides","remote","body")) {
  x <- read_population(case)
  w <- test_weights(case,"dna",x$sites,"no_S8",first)
  m <- matched_profiles(x$sites,x$dna,w)
  before <- profile_effects(m$contrasts,data.frame(analysis=case,method="no_S8"))
  final <- released[released$analysis==case & released$method=="no_S8", ]
  a <- merge(before,final,by=result,suffixes=c("_first","_final"))
  stopifnot(nrow(a)==nrow(final),nrow(a)==nrow(before))
  a$change <- a$value_final-a$value_first
  a$sign_change <- sign(a$value_final)!=sign(a$value_first)
  for (kind in c("chr","pool")) {
    direction <- function(stage) {
      lo <- a[[paste(kind,"lo",stage,sep="_")]]
      hi <- a[[paste(kind,"hi",stage,sep="_")]]
      (lo>0)-(hi<0)
    }
    a[[paste0(kind,"_change")]] <- direction("first")!=direction("final")
  }
  impact[[case]] <- a
}
out <- do.call(rbind,impact)
write_precise(out,file.path(Sys.getenv("BAP1_FOUR_CHECKS","verification/external"),"49d_policy_effect.tsv.gz"))
print(aggregate(cbind(sign_change,chr_change,pool_change)~analysis,out,sum))
print(aggregate(abs(change)~analysis,out,max))
save_comparison(do.call(rbind,ev),file.path(Sys.getenv("BAP1_FOUR_CHECKS","verification/external"),"49d.tsv"))
