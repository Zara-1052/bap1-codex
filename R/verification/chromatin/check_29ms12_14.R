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
source("verification/chromatin/compare_29ms.R")
source("29_marker_signals/count_balance.R")
folder <- file.path(marker_replay,"counts")
design <- record(folder,"fits.tsv")
assignments <- list()
d <- marker_profiles()
sites <- side_key()
profiles <- readRDS(file.path(marker_root,"individual_count_terms.rds"))
# All new models can alter balances and effects. The original
# assignment, and every shared smaller design, must be identical.
base_weights <- list(center=fixed_center_groups(d)$timing_base)
fixed <- fixed_sides()
for (panel in fixed) if (panel$scope[1L]=="complete")
  base_weights[[panel$region[1L]]] <- side_mass(panel,sites)
common <- list()
for (stage in names(count_stages)) {
  out <- if (stage=="ac") marker_compare_root else file.path(marker_compare_root,"extension")
  reference <- if (stage=="ac") archive else folder
  prefix <- paste0("condition_counts_",stage,"_")
  id <- paste0("29ms13_",stage,"_")
  picks <- readRDS(file.path(out,paste0(prefix,"membership.rds")))
  selected <- design[source==stage]
  stopifnot(length(picks)*36L==nrow(selected))
  for (i in seq_len(nrow(selected))) {
    info <- selected[i]
    pick <- picks[[paste(info$region,info$match)]][[info$split+1L]]
    assignments[[length(assignments)+1L]] <- verify_marker_pick(pick,info,folder)
  }
  key <- c("region","adjust")
  name <- paste0(prefix,"support.tsv.gz")
  side_check(paste0(id,"splits"),name,c(key,"split"),
     c("n_regions","n_features","upper_n","lower_n","frac","n_sites","used","right"),
     c("selected","reserved","RNA_held","held","score","holdout","early","adult"))
  name <- paste0(prefix,"unsupported.tsv")
  compare_tables(paste0(id,"failed"),new(name),old(name),c(key,"split"))
  name <- paste0(prefix,"weights.tsv.gz")
  side_check(paste0(id,"weights"),name,c(key,"landmark"),signs=c("first","second"),rtol=0)
  w <- new(name)
  for (band in names(base_weights)) {
    z <- w[region==band & adjust=="original"]
    stopifnot(max(abs(as.matrix(z[,.(first,second)])-base_weights[[band]]))<1e-8)
  }
  if (length(common)) {
    a <- common[[length(common)]]
    b <- w[adjust %in% a$adjust]
    compare_tables(paste0(id,"shared"),b,a,c(key,"landmark"))
  }
  common[[stage]] <- w
  name <- paste0(prefix,"balance.tsv.gz")
  side_check(paste0(id,"terms"),name,c(key,"term","variable"),c("n_regions","n_features"))
  side_signs(paste0(id,"terms"),name,c(key,"term","variable"),"difference",function(d,q)d$matched)
  b <- new(name)
  stopifnot(all(abs(b[matched==TRUE,difference])<1e-6))
  key <- c(key,"mode","summary")
  side_check(paste0("29ms14_",stage,"_samples"),paste0(prefix,"samples.tsv.gz"),c(key,"key"),"rep","contrast")
  side_check(paste0("29ms14_",stage,"_effects"),paste0(prefix,"estimates.tsv"),c(key,"comparison"),
          c("p12_n","adult_n"),c(effect_limits,chromosome_limits))
}
verify_marker_series(assignments,"29ms13")
