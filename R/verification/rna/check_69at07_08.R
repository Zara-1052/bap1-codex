# verification/rna/check_69at07_08.R
# Rscript verification/rna/check_69at07_08.R from research/R in mariner_env
# Source checks allow 1e-8 on interval identities. Use 1e-9 for fitted
# estimates, 1e-12 for matched raw responses and exact membership.
source("shared/formats.R")
source("shared/precision.R")
source("69_age_transfer/recount_models.R")
proof <- "verification/rna"
old <- "../reviews/age_transfer"
out <- "69_age_transfer/tables"
replay <- Sys.getenv("GRANULE_SHARED_REPLAY",file.path(proof,"iterations/granule/shared"))
coverage <- read.delim(file.path(out,"coverage.tsv"))
results <- read.delim(file.path(out,"recount.tsv"))
fits <- readRDS(file.path(out,"age_fit_details.rds"))
keys <- read.delim(file.path(replay,"audit_keys.tsv"))
external <- readRDS(file.path(out,"laas_channels.rds"))
lab <- readRDS(file.path(out,"evoc_pairs.rds"))
summary <- read.delim(file.path(old,"coverage.tsv"))
identity <- c("selection","rule","method","minimum","screen")
denominators <- c(identity,"n","background_only","min_after_omission")
support <- c(identity,"n","ordered_sha")
fields <- c("Laas","evoC","difference")
stopifnot(nrow(coverage)==nrow(summary),all(coverage[denominators]==summary[denominators]),
          all(coverage[support]==keys[support]),max(abs(as.matrix(coverage[fields])-as.matrix(summary[fields])))<1e-9)
per_model <- list()
for (i in seq_along(fits)) {
  key <- keys[i,]
  base <- file.path(replay,paste0("audit",key$model))
  id <- read_npz(paste0(base,"_ids.npz"))$ids+1L
  ref <- read_npz(paste0(base,"_fit.npz"))
  x <- fits[[i]]
  stopifnot(identical(id,x$ids))
  y <- recount_responses(external,lab,key$method,as.character(key$screen),id)
  observed <- aperm(simplify2array(x$contrasts[recount_effects]),c(1,3,2))
  stopifnot(identical(dim(y),dim(ref$responses)),identical(dim(observed),dim(ref$omissions)))
  err <- abs(y-ref$responses)
  diff <- abs(observed-ref$omissions)
  worst <- which(diff==max(diff),arr.ind=TRUE)[1,]
  stopifnot(max(err)<=1e-12,max(diff)<=1e-9)
  per_model[[i]] <- data.frame(key,raw_cells=length(y),max_response=max(err),
       estimate_cells=length(diff),max_effect=max(diff),worst_omission=worst[1]-1L,
       effect=recount_effects[worst[2]],field=audit_fields[worst[3]],
       qr_error=coverage$residual_check[i])
}
tested <- do.call(rbind,per_model)
print(colSums(tested[c("raw_cells","estimate_cells")]))
print(apply(tested[c("max_response","max_effect","qr_error")],2,max,na.rm=TRUE))
write_precise(tested,file.path(proof,"69at07_models.tsv"))

# Compare the audit with the saved audit, unrounded replay and direct
# QR study. The last comparison has 405 rows shared at gain sites.
check_summary <- function(label,x,ref,keys) {
  joined <- merge(x,ref,by=keys,all=TRUE,suffixes=c(".new",".old"))
  stopifnot(nrow(x)==nrow(ref),nrow(joined)==nrow(x),!anyDuplicated(joined[keys]))
  fields <- c("estimate","lo","hi","s11","s12","s21","s22")
  a <- as.matrix(joined[paste0(fields,".new")])
  b <- as.matrix(joined[paste0(fields,".old")])
  delta <- abs(a-b)
  limits <- c(1e-9,1e-8,1e-8,rep(1e-9,4))
  stopifnot(all(sweep(delta,2,limits,"<=")))
  worst <- which(delta==max(delta),arr.ind=TRUE)[1,]
  data.frame(label,rows=nrow(x),cells=length(delta),maximum=max(delta),differing=sum(delta!=0),
       worst_field=fields[worst[2]],worst=paste(unlist(joined[worst[1],keys]),collapse=" "),
       changed_sign=sum(sign(a[,1])!=sign(b[,1])),
       changed_limits=sum((a[,2]>0)!=(b[,2]>0) | (a[,3]<0)!=(b[,3]<0)))
}
role <- c("selection","rule","method","minimum","effect","field")
direct <- read.delim("69_granule_dna/tables/shared_ages.tsv")
published <- read.delim("../investigations/granule_dna/results/shared_ages.tsv")
both <- subset(results,selection=="combined")
common_key <- c("minimum","rule","effect","field")
checks <- rbind(
  check_summary("archived audit",results,read.delim(file.path(old,"recount.tsv")),role),
  check_summary("unrounded audit",results,read.delim(file.path(replay,"audit_full.tsv")),role),
  check_summary("shared new",both,subset(direct,group=="gain"),common_key),
  check_summary("shared archived",both,subset(published,group=="gain"),common_key))
shared_sites <- subset(read.delim("69_granule_dna/tables/shared_ages_coverage.tsv"),group=="gain")
counts <- merge(shared_sites,subset(coverage,selection=="combined"),by=c("screen","minimum","rule"))
stopifnot(nrow(counts)==36L,all(counts$n.x==counts$n.y),all(counts$ordered_sha.x==counts$ordered_sha.y))
print(checks)
write_precise(checks,file.path(proof,"69at07.tsv"))

# Reproduce every number printed from the 12-significant-digit TSV.
log <- readLines(file.path(old,"sensitivity.log"))
items <- strsplit(log," ",fixed=TRUE)
expected <- data.frame(question=vapply(items,"[[","",1),
 target=as.numeric(vapply(items,"[[","",3)),shift=as.numeric(vapply(items,"[[","",8)),
 fraction=as.numeric(vapply(items,function(row) tail(row,1),"")))
sensitivity <- read.delim(file.path(out,"oxidation_sensitivity.tsv"))
observed <- subset(sensitivity,version=="12_digits")
unrounded <- subset(sensitivity,version=="full")
columns <- c("target","oxbs_bias_points_per_sd","fraction_remaining")
stopifnot(identical(expected$question,observed$question))
delta <- abs(as.matrix(expected[2:4])-as.matrix(observed[columns]))
stopifnot(max(delta)<=1e-14)
changes <- abs(as.matrix(observed[columns])-as.matrix(unrounded[columns]))
final <- data.frame(expected,maximum_logged_error=apply(delta,1,max),max_source_rounding=apply(changes,1,max))
print(final)
write_precise(final,file.path(proof,"69at08.tsv"))
