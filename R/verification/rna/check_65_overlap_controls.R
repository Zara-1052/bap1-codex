# Rscript verification/rna/check_65_overlap_controls.R (mariner_env).
source("verification/rna/overlap_checks.R")
source("shared/formats.R")
out <- file.path(overlap,"controls")
old <- file.path(review,"controls")
replay <- file.path(reference,"controls")
x <- read_o("libraries.tsv",out)
y <- read_o("libraries.tsv",old)
check(x,y,"control libraries")
identity <- read_o("identity.tsv",out)
check(identity,read_o("identity.tsv",old),"all controls and remaps",key=c("comparison","input1","input2"))
stopifnot(nrow(identity)==83L,sum(identity$comparison=="same_public_other_reference")==3L,
          max(identity$fraction_unoriented[startsWith(identity$comparison,"Dev")])<.01,
          min(identity$overlap_smaller[!startsWith(identity$comparison,"Dev")])>.996)
# Numeric double keys represent all encoded integers exactly below 2^53.
np <- reticulate::import("numpy",convert=FALSE)
original_keys <- function(stem,reference) {
  file <- file.path(replay,paste0(stem,"_",reference,".npy"))
  array_from_file(np$load(file,allow_pickle=FALSE)$astype("float64"))
}
for (i in seq_len(nrow(x))) {
  key <- x$sample_sheet[i]
  d <- readRDS(file.path(out,paste0(key,".rds")))
  stem <- tools::file_path_sans_ext(basename(x$source[i]))
  check(data.frame(id=d$keys),data.frame(id=original_keys(stem,"lab")),paste(key,"all unique keys"))
  if (file.exists(file.path(out,paste0(stem,"_full.rds")))) {
    full <- readRDS(file.path(out,paste0(stem,"_full.rds")))
    check(data.frame(id=full),data.frame(id=original_keys(stem,"full")),paste(key,"remapped keys"))
  }
}
d <- read_o("concentration.tsv.gz",out)
stopifnot(nrow(d)==2*(40830L+39337L),sum(d$used_floor)==4L,any(!is.finite(d$original)),
          all(d$stored[d$used_floor]==0))
check(data.frame(Conc=d$floored),data.frame(Conc=d$stored),"group means versus stored concentrations")
profile <- read_o("profiles.tsv.gz",out)
profile$i <- match(profile$sample,unique(profile$sample))
ref <- read_o("raw_profile.tsv.gz",replay)
check(profile[names(ref)],ref,"every retained raw profile count")
d <- read_o("count_correspondence.tsv",out)
check(d,read_o("count_correspondence.tsv",old),"laboratory residuals and public group means",
      key=c("group","raw","DPA"),atol=1e-10,rtol=1e-10)
save_checks("overlap_controls")
