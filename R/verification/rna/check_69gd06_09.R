# verification/rna/check_69gd06_09.R
# Rscript verification/rna/check_69gd06_09.R from research/R in mariner_env
# Count-derived proportions need only serialization error. Reference word
# z scores allow 1e-11 for log and variance implementations. After fitting,
# allow 1e-9 point and 1e-8 interval error as in the original fit checks.
source("shared/formats.R")
source("shared/precision.R")
root <- "69_granule_dna/tables"
old <- "../investigations/granule_dna/results/all"
instrument <- Sys.getenv("GRANULE_MODELS_REPLAY","verification/rna/iterations/granule/models")
sites <- readRDS(file.path(root,"sites.rds"))
design <- read_npz(file.path(instrument,"design.npz"))
records <- list()
error <- function(key,x,y,tolerance) {
  stopifnot(length(x)>0L,length(x)==length(y),identical(is.na(as.vector(x)),is.na(as.vector(y))))
  differences <- abs(as.numeric(x)-as.numeric(y))
  i <- which.max(differences)
  if (differences[i]>tolerance) stop(key," at ",i," ",as.vector(x)[i]," versus ",as.vector(y)[i])
  data.frame(key,cells=length(x),differences=sum(differences!=0,na.rm=TRUE),
             maximum=differences[i],index=i,tolerance)
}
records$x <- error("full seven-column design",sites$design,design$x,1e-11)
for (method in names(sites$sign)) {
  records[[method]] <- error(method,sites$sign[[method]],design[[method]],0)
}
profiles <- readRDS("53_sequence/tables/profiles.rds")$profiles
records$profiles <- error("neighbor word predictors",profiles["primary",,],design$labels,1e-11)
summary <- read.delim(file.path(old,"main.tsv.gz"))
support <- read.delim(file.path(old,"main_coverage.tsv.gz"))
screens <- read.delim(file.path(old,"main_screens.tsv.gz"))
roles <- read.delim(file.path(root,"site_support.tsv"))
keys <- function(d,fields) do.call(paste,c(d[fields],sep="\t"))
ordered <- function(a,b,fields) {
  i <- match(keys(a,fields),keys(b,fields))
  stopifnot(!anyDuplicated(b[fields]),!anyNA(i),!anyDuplicated(i))
  b[i,]
}
for (variable in c("paired_BS","paired_OxBS","paired_both","paired_BS_aligned","merged_all_and_reference")) {
  coverage <- switch(variable,paired_both="same1",merged_all_and_reference="any","paired1")
  method <- switch(variable,paired_BS_aligned="aligned",merged_all_and_reference="merged","score")
  assay <- if (variable=="paired_OxBS") "M" else "T"
  ids <- which(support$method==method & support$coverage==coverage & support$assay==assay)
  # Aligned was presented only in gain/loss. The other groups are a
  # descriptive extension in 69gd06, with no original aligned model.
  ref <- support[ids,]
  a <- ordered(ref,roles,c("split","group"))
  records[[variable]] <- error(variable,a[[variable]],ref$n,0)
}

# Same signed positions and magnitudes in the worked screen 11 target list.
pairs <- read.delim(file.path(root,"gain11.tsv.gz"))
counts <- which(sites$masks[,"gain_11"])
i <- match(pairs$chrom*1e9+pairs$pos,sites$id$chrom*1e9+sites$id$pos)
stopifnot(!anyNA(i),!anyDuplicated(i),all(i %in% counts),all(design$aligned[i]!=0L),
          identical(pairs$favored,ifelse(design$aligned[i]>0,"plus","minus")))
memberships <- read.delim(file.path(instrument,"all/main_members.tsv.gz"))
member <- subset(memberships,group=="gain" & split==11 & method=="aligned" &
                   coverage=="paired1" & assay=="T")
stopifnot(nrow(member)==1L,member$ordered_sha==paste0(openssl::sha256(writeBin(i-1L,raw(),size=4L,endian="little"))))
records$gain11 <- error("worked signed changes",pairs$gap_change_points,pairs$P21_gap-pairs$P7_gap,1e-12)
rows <- read.delim(file.path(root,"aligned_screens.tsv.gz"))
rows$split <- rows$screen
raw <- subset(screens,coverage=="paired1" & assay=="T" & method=="aligned")
for (stage in c("P7","P21","change")) {
  ref <- ordered(rows,raw[raw$stage==stage,],c("split","group","endpoint"))
  records[[stage]] <- error(paste("oriented screen estimates",stage),rows[[stage]],ref$estimate,1e-9)
}

# The full four-screen intervals are checked against the original directly.
for (name in c("aligned_change.tsv.gz","common_score_change.tsv","merged_chemistry.tsv")) {
  x <- read.delim(file.path(root,name))
  x$stage <- x$measure
  if (name=="aligned_change.tsv.gz") {
    x$assay <- "T"
    x$endpoint <- "gap"
    y <- subset(summary,method=="aligned" & coverage=="paired1")
  } else if (name=="common_score_change.tsv") {
    x$group <- "gain"
    x$endpoint <- "A"
    y <- subset(summary,method=="score" & coverage=="same1")
  } else y <- subset(summary,method=="merged" & coverage=="any")
  ref <- ordered(x,y,c("group","assay","endpoint","stage"))
  for (field in c("value","lo","hi","minimum","maximum")) {
    key <- paste(name,field)
    fresh <- switch(field,minimum="min_split",maximum="max_split",field)
    records[[key]] <- error(key,x[[fresh]],ref[[field]],if (field %in% c("lo","hi")) 1e-8 else 1e-9)
  }
}
merged <- read.delim(file.path(root,"merged_coverage.tsv"))
merged$split <- merged$screen
reference <- ordered(merged,subset(support,coverage=="any"),c("group","split"))
stopifnot(all(merged$sites==reference$n),all(merged$smallest==reference$lowest))

# Reconstruct each interval for the single-screen worked regression
# from source-instrumented chromosome omissions before screen averaging.
one <- read.delim(file.path(root,"score_11.tsv"))
jack <- read_npz(file.path(instrument,"all/main_jackknife.npz"))
terms <- read.delim(file.path(instrument,"all/main_keys.tsv.gz"))
wanted <- which(terms$group=="gain" & terms$split==11 & terms$method=="score" &
                  terms$assay=="T" & terms$coverage=="paired1")
terms$id <- seq_len(nrow(terms))
one$endpoint <- one$term
one$stage <- one$measure
j <- ordered(one,terms[wanted,],c("endpoint","stage"))$id
draws <- jack$omissions[j,,drop=FALSE]
half <- qt(.975,18)*sqrt(18/19*rowSums((draws[,-1]-rowMeans(draws[,-1]))^2))
records$fit <- error("single-screen fitted terms",one$value,draws[,1],1e-9)
records$lo <- error("single-screen lower limits",one$lo,draws[,1]-half,1e-8)
records$hi <- error("single-screen upper limits",one$hi,draws[,1]+half,1e-8)
moments <- readRDS(file.path(root,"score_11_moments.rds"))
records$moment <- error("single-screen moments per dyad",moments/one$sites[1],
                        aperm(jack$moments[1,,,],c(2,3,1))/one$sites[1],1e-9)
result <- do.call(rbind,records)
print(result)
write_precise(result,"verification/rna/69gd06_09.tsv")
