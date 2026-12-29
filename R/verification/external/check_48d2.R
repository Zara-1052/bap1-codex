# Rscript verification/external/check_48d2.R
# Compare membership and missing denominators exactly. The 10-digit
# exports have the same 2e-9 absolute and 5.1e-10 relative tolerances
# as 48d, including multiplication before vs after group contrasts.
# Test all signs exactly, including zero. The stopped run has no estimate.
source("shared/formats.R")
source("verification/core/compare.R")
suppressPackageStartupMessages(library(dplyr))
tables <- Sys.getenv("BAP1_FOUR_REGIONS","48_inside_genes/tables")
out <- Sys.getenv("BAP1_SHARE_ORDER","48_inside_genes/historical")
checks <- Sys.getenv("BAP1_FOUR_CHECKS","verification/external")
original <- "../investigations/inside_genes/results"
old <- readLines("../logs/inside_four_est.log")
final <- readLines("../logs/inside_four_typed.log")
stopifnot(any(trimws(old)=="assert has_share.all()"),any(grepl("^exit 1 at",old)),
          any(grepl("^exit 0 at",final)))
data.table::setDTthreads(1L)

# Check both historical BED receipts and the center assignments. Use
# sorted endpoints, independently of the GenomicRanges implementation.
source_files <- read_tsv(file.path(tables,"control_beds.tsv"))
keys <- read_tsv("../investigations/polycomb/results/methyl_keys_main.tsv")
expected <- keys[c("landmark","chrom","center")]
expected$start <- expected$center
expected$end <- expected$center+1L
for (i in seq_len(nrow(source_files))) {
  digest <- source_files$sha256[i]
  lines <- grep(digest,old,value=TRUE)
  stopifnot(length(lines)==1L,lines %in% final)
  path <- strsplit(lines," ",fixed=TRUE)[[1]][2]
  stopifnot(basename(path)==source_files$file[i],digest::digest(file=path,algo="sha256")==digest)
  bed <- data.table::fread(path,header=FALSE,select=1:3)
  stopifnot(nrow(bed)==source_files$rows[i])
  hits <- integer(nrow(expected))
  for(chr in unique(expected$chrom)) {
    j <- which(expected$chrom==chr)
    x <- expected$center[j]
    hits[j] <- findInterval(x,sort(bed$V2[bed$V1==chr]))-findInterval(x,sort(bed$V3[bed$V1==chr]))
  }
  expected[[paste0(source_files$mark[i],"_hits")]] <- hits
}
expected$active <- expected$ac_hits>0 & expected$me3_hits==0
observed <- read_tsv(file.path(tables,"control_centers.tsv.gz"))
tests <- list(center=compare_tables(observed,expected,"48c2","landmark"))
stopifnot(!anyDuplicated(observed$landmark))

# Use the original 48b counterpart and the archived pool order.
d <- read_parquet(file.path(original,"four_dna.parquet"))
x <- d[d$scope=="window", ]
labels <- read_tsv("../investigations/acquisition/results/libraries.tsv")
i <- match(x$landmark,expected$landmark)
stopifnot(!anyNA(i),!anyDuplicated(x$landmark),nrow(x)==nrow(expected),all(labels$offset==0:15))
undefined <- bind_rows(lapply(0:15,function(offset) {
  m <- x[[paste0("M",offset)]]
  h <- x[[paste0("H",offset)]]
  take <- which(!is.finite(h/(m+h)))
  if(length(take)) data.frame(landmark=x$landmark[take],n_cpg=x$n[take],
      sample=labels$sample_id[offset+1L],M=m[take],H=h[take],chrom=x$chrom[take],center=expected$center[i[take]])
}))
stopifnot(nrow(undefined)>0,!anyDuplicated(undefined[c("landmark","sample")]))
tests$undefined <- compare_tables(read_tsv(file.path(out,"undefined.tsv")),undefined,"undefined",c("landmark","sample"))

# The successful run reports both the pooled effect and each split.
terms <- read_tsv(file.path(out,"split_shares.tsv"))
k <- c("program","split","contrast","stage")
pooled <- read_tsv(file.path(original,"four_effects.tsv.gz")) %>%
  filter(scope=="window",selection=="supported",form=="share_region",stage %in% c("adult","P12","interaction")) %>%
  mutate(split=-1L)
splits <- read_tsv(file.path(original,"four_disjoint.tsv.gz")) %>% filter(form=="share_region")
want <- bind_rows(pooled,splits) %>% select(all_of(k),value)
stopifnot(!anyDuplicated(terms[k]),!anyDuplicated(want[k]))
tests$values <- compare_tables(mutate(terms,direction=sign(value)),mutate(want,direction=sign(value)),
          "terms",k,"value",atol=2e-9,rtol=5.1e-10)
mass <- read_tsv(file.path(out,"retained_mass.tsv")) %>% filter(split==-1) %>% select(program,arm,mass,eligible)
support <- read_tsv(file.path(original,"four_support.tsv")) %>%
  filter(scope=="window",selection=="supported",mode=="share") %>% select(program,arm,mass,eligible)
tests$mass <- compare_tables(mass,support,"support",c("program","arm"),"mass",atol=2e-9,rtol=5.1e-10)
save_comparison(bind_rows(tests),file.path(checks,"48d2.tsv"))
