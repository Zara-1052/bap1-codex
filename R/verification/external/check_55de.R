# Rscript verification/external/check_55de.R
# Match the check for 55b. Geography uses the same fixed-weight model
# and 11-digit export. Keep all threshold counts, bins, iteration counts
# and support labels exact even in high-threshold weak-support fits.
source("verification/core/compare.R")
source("55_regulatory/local_matches.R")
data.table::setDTthreads(1L)
tables <- Sys.getenv("BAP1_GEO_TABLES","55_regulatory/tables")
old <- "../investigations/regulatory_dna/results"
report <- Sys.getenv("BAP1_GEO_CHECK","verification/external/55de.tsv")
fields <- c("early","adult","test_sex","direction","scope","model")
keys <- list(geography_support=fields,geography_screens=c(fields,"arm"),
   geography=c("scope","model","arm","endpoint"),geography_problems=fields,
   upward_ub_weights=c(fields,"arm","site"),imaging_inputs="name")
ev <- list()
for (tag in names(keys)) {
  key <- keys[[tag]]
  file <- paste0(tag,if (tag %in% c("imaging_inputs","geography_problems")) ".tsv" else ".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(old,file))
  if (tag=="imaging_inputs" && !grepl("supplied",tables)) {
    x$sha256 <- y$sha256 <- NULL
  }
  stopifnot(!anyDuplicated(x[key]),!anyDuplicated(y[key]))
  fixed <- c(key,"eligible_case","eligible_other","n_control","n_case","strata","initial_mass",
     "variables","updates","status","retained","genes","bins",paste0("n_",calls),
     "chrom","start","n","complete","sha256","min_spots","max_spots")
  num <- setdiff(names(x),fixed)
  if (tag=="upward_ub_weights") {
    stopifnot(min(x$weight)>0,min(y$weight)>0)
    ev$weights <- compare_tables(x[c(key,"weight")],y[c(key,"weight")],"weights",key,"weight",1e-11)
  }
  if (tag=="geography") {
    a <- x[x$endpoint %in% outcome_names, ]
    b <- y[y$endpoint %in% outcome_names, ]
    a[num] <- lapply(a[num],sign)
    b[num] <- lapply(b[num],sign)
    ev$signs <- compare_tables(a,b,"directions",key)
  }
  ev[[tag]] <- compare_tables(x,y,tag,key,num,1e-8,5.1e-10)
}
# Check the full coding overlap decision by counting endpoints separately.
# With a unique overlap, the most recent start need not be the overlapping
# gene if a shorter nested gene has ended. Find the exact ID by range join.
m <- readRDS(file.path(tables,"neighborhoods.rds"))
genes <- data.table::as.data.table(subset(read_tsv("../results/core/genes.tsv.gz"),gene_type=="protein_coding"))
genes$end <- genes$end-1L
data.table::setkey(genes,chrom,start,end)
q <- data.table::as.data.table(m[c("chrom","start","end","site")])
q$end <- q$end-1L
index <- data.table::foverlaps(q,genes,by.x=c("chrom","start","end"),which=TRUE,nomatch=NULL)
times <- tabulate(index$xid,nrow(m))
i <- index$xid
j <- index$yid
ok <- times[i]==1L & q$start[i]>=genes$start[j] & q$end[i]<=genes$end[j]
assigned <- rep(NA_character_,nrow(m))
assigned[i[ok]] <- genes$gene_id[j[ok]]
ev$locations <- compare_tables(m[c("site","overlaps","gene")],
         data.frame(site=m$site,overlaps=times,gene=assigned),"coding_gene","site")
reference_file <- Sys.glob("verification/external/iterations/55_locations/replay_*/regions.parquet")
reference <- read_parquet(tail(reference_file,1))
ev$mapping <- compare_tables(m[names(reference)],reference,"reference_grid","site",
                 grep("^R[012]_",names(reference),value=TRUE),1e-9)
# The fully reconstructed profiles must preserve the supplied-bin joins.
if (!grepl("supplied",tables)) {
  prior <- readRDS("55_regulatory/supplied_takei/neighborhoods.rds")
  ev$positions <- compare_tables(m,prior,"connected_profiles","site",grep("^R[012]_",names(m),value=TRUE),1e-9)
}
save_comparison(do.call(rbind,ev),report)
