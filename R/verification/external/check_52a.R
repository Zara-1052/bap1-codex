# Rscript verification/external/check_52a.R
# Compare exact sample counts and integer neighborhood features for
# every measured dyad. Verify source and product digests separately
# because RDS and NPZ store the data differently.
source("shared/formats.R")
source("shared/precision.R")
source("verification/core/compare.R")
folder <- "52_neighbors"
ref <- "../investigations/dyads"
packed <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained")
a <- read_tsv(file.path(folder,"tables/sites_with_counts.tsv"))
b <- read_tsv(file.path(ref,"results/sites_with_counts.tsv"))
digest <- function(f) digest::digest(file=f,algo="sha256")
stopifnot(all(a$code==digest(file.path(folder,"section_52a_counts.R"))),
          all(b$code==digest(file.path(ref,"site_counts.py"))))
save_comparison(compare_tables(a[1:4],b[1:4],"site_manifest"),"verification/external/52a.tsv")
audit <- gaps <- list()
for (i in seq_len(nrow(b))) {
  chr <- a$chrom[i]
  file <- file.path(folder,"counts",paste0(chr,".rds"))
  orig <- file.path(packed,"dyads/site_counts",paste0(chr,".npz"))
  stopifnot(digest(file)==a$sha256[i],digest(orig)==b$sha256[i])
  for (age in c("P12","adult"))
    stopifnot(a[[age]][i]==digest(file.path("01_measurements/counts",age,paste0(chr,".rds"))),
              b[[age]][i]==digest(file.path(packed,"quant",age,paste0(chr,".npz"))))
  x <- readRDS(file)
  y <- read_npz(orig)
  stopifnot(setequal(names(x),names(y)))
  for (field in names(x)) {
    left <- x[[field]]
    right <- y[[field]]
    stopifnot(identical(dim(left),dim(right)),length(left)==length(right))
    audit[[paste(chr,field)]] <- data.frame(chr,field,n=length(left),changed=sum(left!=right))
  }
  n <- x$counts[,,3]+x$counts[,,4]
  lost <- which(n==0,arr.ind=TRUE)
  if (nrow(lost)) gaps[[chr]] <- data.frame(chr,pos=x$pos[lost[,1]],sample=colnames(n)[lost[,2]])
  cat(chr,nrow(n),"dyads checked\n")
}
changes <- do.call(rbind,audit)
write_precise(changes,"verification/external/52a_values.tsv")
write_precise(do.call(rbind,gaps),"verification/external/52a_missing.tsv")
print(aggregate(cbind(n,changed)~field,changes,sum))
stopifnot(all(changes$changed==0))
