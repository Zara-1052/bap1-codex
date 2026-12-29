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
source("29_polycomb/active_loci.R")
out <- prediction_root
report <- new("identity_predictions.tsv.gz")
folds <- new("folds.tsv")
candidates <- prediction_data()
for (version in identity_options) {
  x <- prediction_data(version=version)
  stopifnot(identical(x$landmark,candidates$landmark))
  modified <- names(x)[vapply(names(x),function(k)!identical(candidates[[k]],x[[k]]),TRUE)]
  stopifnot(all(grepl("^((f_|n_)?e_z(ac|ub)_|early_z_minus_zac)",modified)))
  for (kind in c("tree","ridge")) {
    fitted <- new(kind,version,"models.tsv")
    design <- readRDS(file.path(out,"predictors.rds"))[[kind]]
    selected <- vapply(design,function(features) any(modified %in% features),TRUE)
    if (version!="recorded") stopifnot(all(selected==fitted$refit))
    for (study in c("training","holdout")) {
      i <- which(report$version==version & report$kind==kind & report$evaluation==study)
      scores <- report[i]
      original <- readRDS(file.path(out,kind,"recorded",paste0(study,".rds")))$traces
      fresh <- readRDS(file.path(out,kind,version,paste0(study,".rds")))$traces
      stopifnot(identical(original$landmark,fresh$landmark))
      fields <- paste(scores$model,scores$outcome,sep="__")
      stopifnot(all((fields %in% names(fresh))==scores$refitted))
      check <- rbindlist(lapply(seq_along(fields),function(j) {
        values <- original[[scores$outcome[j]]]
        baseline <- original[[fields[j]]]
        y <- if (scores$refitted[j]) fresh[[fields[j]]] else baseline
        data.table(model=scores$model[j],outcome=scores$outcome[j],
             q2=1-mean((y-values)^2)/mean((values-mean(values))^2),
             sign_changes=sum(sign(y)!=sign(baseline)),largest=max(abs(y-baseline)))
      }))
      compare_tables(paste("29d5",version,kind,study,sep="_"),check,scores[,names(check),with=FALSE],
                     c("model","outcome"),c("q2","largest"),atol=2e-14)
    }
  }
}
summary <- report[model=="all" & outcome=="me3_d" & evaluation=="holdout",
              .(kind,version,n,q2,change_q2,sign_changes)]
print(summary)
write_precise(summary,"verification/chromatin/fields/29d5_full_predictions.tsv")
