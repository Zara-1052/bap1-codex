# Rscript verification/external/check_51j.R
# Every eligible observation, all 32 integer rates and the original
# reciprocal site weights must agree exactly. Validate digests against
# their respective containers before opening either version.
source("shared/formats.R")
source("shared/precision.R")
source("verification/core/compare.R")
tables <- "51_dyads/tables"
ref <- "../investigations/dyads/results"
original <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/dyads/matches")
a <- read_tsv(file.path(tables,"conditional_inputs.tsv"))
b <- read_tsv(file.path(ref,"conditional_inputs.tsv"))
save_comparison(compare_tables(a[-6],b[-6],"paired_inputs"),"verification/external/51j.tsv")
counts <- list()
for (i in seq_len(nrow(a))) {
  tag <- paste(a$panel[i],a$chrom[i],a$window[i],sep="_")
  path <- file.path("51_dyads/matches",paste0(tag,".rds"))
  previous <- file.path(original,paste0(tag,".npz"))
  stopifnot(digest::digest(file=path,algo="sha256")==a$sha256[i],
            digest::digest(file=previous,algo="sha256")==b$sha256[i])
  fresh <- readRDS(path)
  source <- read_npz(previous)
  stopifnot(setequal(names(fresh),names(source)))
  differences <- vapply(names(fresh),function(key) {
    stopifnot(length(fresh[[key]])==length(source[[key]]),identical(dim(fresh[[key]]),dim(source[[key]])))
    sum(fresh[[key]]!=source[[key]])
  },0)
  counts[[tag]] <- data.frame(a[i,1:5],values=sum(lengths(fresh)),as.list(differences),row.names=NULL)
}
results <- do.call(rbind,counts)
write_precise(results,"verification/external/51j_members.tsv")
print(colSums(results[c("n_site","values","region","dyad","weight","rates")]))
stopifnot(sum(as.matrix(results[c("region","dyad","weight","rates")]))==0)
