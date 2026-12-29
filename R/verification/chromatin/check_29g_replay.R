source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
# Compare each measurement, selected representative and predictor
# column, including failed matches. The archived first release
# summarized chromosome omissions with extrema. The private replay
# exposes all of them for a direct comparison. Use the same 5e-10
# absolute and 5e-11 relative linear-algebra bounds as 29g06.
source("29_gene_links/local_regression.R")
out <- link_root
scratch <- Sys.getenv("BAP1_GENELINK_REPLAY")
if (!nzchar(scratch)) stop("Run replay_29g.py first in a fresh BAP1_GENELINK_REPLAY")
picked <- record(scratch,"chosen.tsv.gz")
choices <- record(scratch,"selection.tsv.gz")
all_pairs <- record(scratch,"pairs.tsv.gz")
terms <- record(scratch,"gene_terms.tsv")
model_key <- record(scratch,"scales.tsv")
local <- as.data.table(read_panel("ub","local"))
audit <- list()
for (use in c("training","holdout","all")) {
  tag <- paste0("29g_replay_",use,"_")
  d <- linked_sites(use)
  prefix <- paste0("genelink_",use,"_")
  x <- new(paste0(prefix,"representatives.tsv.gz"))
  fields <- c("definition","landmark","ensembl","name")
  compare_tables(paste0(tag,"representatives"),x[,..fields],picked[scope==use,..fields],c("definition","ensembl"))
  x <- new(paste0(prefix,"selected.tsv.gz"))
  y <- choices[scope==use,!"scope"]
  y[,value:=float32(value)]
  compare_tables(paste0(tag,"chosen"),x[,!c("lo","hi")],y,c("definition","score","landmark"))
  compare_tables(paste0(tag,"pairs"),new(paste0("within_gene_",use,"_all_pairs.tsv.gz")),
      all_pairs[scope==use,!"scope"],c("ensembl","left","right"))
  fitted <- new(paste0(prefix,"support.tsv.gz"))
  source_fit <- terms[scope==use]
  k <- c("definition","score","mode")
  stopifnot(nrow(fitted)==nrow(source_fit))
  expected <- old(paste0(prefix,"support.tsv.gz"))
  compare_tables(paste0(tag,"support"),source_fit[,c(k,"reason"),with=FALSE],
       expected[,c(k,"reason"),with=FALSE],k)
  for (i in seq_len(nrow(source_fit))) {
    row <- source_fit[i]
    members <- x[definition==row$definition & score==row$score]
    design <- gene_site_design(d[match(members$landmark,landmark)],row$mode)
    stopifnot(nrow(design)==row$n)
    if (ncol(design)) stopifnot(paste(colnames(design),collapse=",")==row$fields)
  }

  measured <- readRDS(file.path(out,paste0("scales_",use,"_populations.rds")))
  results <- readRDS(file.path(out,paste0("scales_",use,"_refits.rds")))
  source <- reticulate::import("pandas",convert=FALSE)
  released <- as.data.table(reticulate::py_to_r(source$read_csv(
    file.path(reference,paste0("scales_",use,".tsv")),sep="\t",float_precision="round_trip")))
  for (i in which(model_key$scope==use)) {
    row <- model_key[i]
    sites <- measured[[row$definition]]
    original <- read_npz(file.path(scratch,paste0(row$index,".npz")))
    library <- paired_predictors(sites,row$mark,local)
    design <- context_design(sites,row$mode,row$definition)
    targets <- measurement_targets(row$mark)
    y <- as.matrix(sites[,..targets])
    result <- results[[row$definition]][[paste(row$mark,row$mode,sep="_")]]
    labels <- c("all",dimnames(result$leave)[[1L]])
    stopifnot(paste(labels,collapse=",")==row$omissions,paste(targets,collapse=",")==row$targets,
              nrow(sites)==row$n,identical(dim(design),dim(original$design)),
              identical(dim(library),dim(original$library)),identical(dim(y),dim(original$outcomes)))
    lib_err <- max(abs(original$library-library))
    x_err <- max(abs(original$design-design))
    y_err <- max(abs(original$outcomes-y))
    if (lib_err>1e-13 || x_err>1e-11 || y_err>1e-12) {
      print(list(row=row,lib=lib_err,design=x_err,outcome=y_err))
      stop("Different model input")
    }
    a <- array(NA_real_,dim=dim(original$estimates))
    a[1L,,] <- result$full$slopes
    a[-1L,,] <- result$leave
    gap <- abs(a-original$estimates)
    stopifnot(all(gap<=5e-10+5e-11*abs(original$estimates)))
    b <- released[definition==row$definition & mark==row$mark & mode==row$mode]
    historical <- as.vector(t(original$estimates[1L,,]))
    restored <- abs(b$slope-historical)
    if (any(sign(historical)!=sign(b$slope))) {
      print(cbind(b,historical)[sign(historical)!=sign(slope)])
      stop("Source release sign not recovered")
    }
    # z_d in the extended model is the adjustment itself. Log
    # every rounding-level sign difference before setting this
    # duplicated outcome aside in the corrected interpretation.
    redundant <- row$mode=="extended" & targets=="z_d"
    flips <- sign(a)!=sign(original$estimates)
    if (any(flips[,,!redundant])) stop("Unexpected sign difference in refit ",row$index)
    audit[[i]] <- cbind(row[,.(scope,definition,mark,mode,n)],data.table(
       predictors=ncol(design),outcomes=ncol(y),fits=length(labels),coefficients=length(a),
       library_gap=lib_err,design_gap=x_err,response_gap=y_err,max_abs=max(gap),
       source_release_gap=max(restored),redundant_sign_changes=sum(flips)))
  }
}
summary <- rbindlist(audit)
print(summary[,.(n=sum(n),models=sum(fits),coefficients=sum(coefficients),largest=max(max_abs),
      max_design=max(design_gap),max_response=max(response_gap),source_release=max(source_release_gap),
      redundant_flips=sum(redundant_sign_changes)),by=scope])
write_precise(summary,"verification/chromatin/fields/29g_replay.tsv")
