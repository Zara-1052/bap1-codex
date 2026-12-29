# Rscript verification/rna/check_65_fixed_counts.R (mariner_env).
source("verification/rna/overlap_checks.R")
source("shared/formats.R")
original <- file.path("verification/rna/iterations/65_fixed/edge")
d <- read_o("counts.tsv.gz",direct)
ref <- read_o("counts.tsv.gz",final)
check(d,ref,"every site, class, count and developmental label",hits="FDR",signed="Fold")
m <- read_o("libraries.tsv",direct)
r <- read_o("libraries.tsv",final)
common <- intersect(names(m),names(r))
stopifnot(setequal(setdiff(names(r),common),c("basis","helper","script","hash","bytes")))
check(m[common],r[common],"all library and depth inputs")
# Historical code and source-file hashes are provenance only. Pair
# the original receipts to each row before verifying those fields.
records <- file.path("../investigations/masking/results",c("paired_counts_ub_6.tsv","paired_counts_ub_3.tsv"))
u <- rbind(read.delim(records[1]),subset(read.delim(records[2]),index=="full"))
provenance <- c("basis","helper","script","hash","bytes")
check(u[provenance],r[provenance],"upstream source receipts")
check(read_o("paired.tsv.gz",direct),read_o("paired.tsv.gz",final),"parent by adult support",key="dev_id",signed="pair_logFC")
a <- read_o("overlaps.tsv",direct)
b <- read_o("overlaps.tsv",final)
check(a[names(b)],b,"all 216 original GRanges cross-checks",
      key=c("series","geometry","query","target","population","direction","response"))
ref_counts <- read_o("midpoint_checks.tsv.gz",direct)
i <- match(paste(ref_counts$region,ref_counts$dev_id),paste(ref$region,ref$dev_id))
j <- match(ref_counts$sample,names(ref))
stopifnot(nrow(ref_counts)==18*3*19,!anyNA(i),!anyNA(j))
values <- as.matrix(ref[unique(ref_counts$sample)])
check(data.frame(exact=ref_counts$exact),data.frame(exact=values[cbind(i,match(ref_counts$sample,colnames(values)))]),
      "midpoint probes")
check(read_o("norm.tsv",direct),read_o("norm.tsv",final),"all normalization factors")
test <- read_o("tests.tsv.gz",direct)
archived <- read_o("tests.tsv.gz",final)
check(test,archived,"all fitted statistics",hits="q",signed="coefficient",atol=1e-9,rtol=1e-10)
check(test[c("p","q")],archived[c("p","q")],"reported probability tails",atol=0,rtol=1e-8,hits="q",signed=c("p","q"))
identities <- list()
frame <- function(z) if (is.null(dim(z))) data.frame(value=z) else as.data.frame(z)
for (file in list.files(file.path(direct,"models"),pattern="[.]rds$")) {
  current <- readRDS(file.path(direct,"models",file))
  source <- readRDS(file.path(original,file))
  stopifnot(identical(names(current),names(source)),identical(rownames(current$statistics),rownames(source$statistics)))
  for (field in names(current)) {
    x <- current[[field]]
    y <- source[[field]]
    identities[[paste(file,field)]] <- data.frame(file,field,identical=identical(x,y))
    check(frame(x),frame(y),paste(file,field),atol=1e-9,rtol=1e-10,
          signed=c("logFC","conditionmutant","PValue"))
  }
  check(current$statistics["PValue"],source$statistics["PValue"],paste(file,"tails"),
        atol=0,rtol=1e-8,hits="PValue",signed="PValue")
}
write_precise(do.call(rbind,identities),file.path("verification/rna",paste0("65_fixed_bitwise",Sys.getenv("CHECK_SUFFIX",""),".tsv")))
save_checks("fixed_counts")
