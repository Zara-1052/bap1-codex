# All fitted rows and predictor values, coefficients and leave-one-
# chromosome estimates, including every nominal library per outcome.
# Array comparison tolerances are those of the R QR vs source SVD fit.
source("verification/contacts/partner_results.R")
reticulate::source_python("verification/contacts/replay_29p_models.py")
program <- load_private_program(normalizePath(".."),Sys.getenv("BAP1_WORK","/data2/codex/work"),
                                Sys.getenv("BAP1_REPOS","/data2/codex/repos"))
checks <- comparisons <- list()
check_array <- function(a,b,scope,label,field,tolerance=1e-9,relative=1e-10) {
  stopifnot(identical(dim(a),dim(b)),!anyNA(a),!anyNA(b))
  gap <- abs(a-b)
  worst <- which.max(gap)
  data.table(scope,label,field,n=length(a),max_abs=gap[worst],
      ref=b[worst],actual=a[worst],index=paste(arrayInd(worst,dim(a))[1,],collapse=","),
      failures=sum(gap>tolerance+relative*abs(b)))
}
for (group in scopes) {
  checks[[group]] <- compare_effects(paste0("regressions_",group),
                c("panel","model","predictor","readout"),model=TRUE)
  ref <- source_regressions(group)
  fits <- readRDS(file.path(out,paste0("pif_fits_",group,".rds")))
  stopifnot(identical(names(fits),names(ref$sites)))
  for (name in names(fits)) {
    fit <- fits[[name]]
    stopifnot(identical(as.numeric(fit$site),as.numeric(ref$sites[[name]])),
              identical(colnames(fit$predictors),names(ref$predictors[[name]])))
    comparisons[[paste(group,name)]] <- rbind(
      check_array(fit$predictors,as.matrix(ref$predictors[[name]]),group,name,"model input",1e-11,1e-13),
      check_array(fit$slopes,ref$coefficients[[name]],group,name,"all coefficients"),
      check_array(fit$omitted,ref$omissions[[name]],group,name,"omitted fits"))
  }
  pairs <- readRDS(file.path(out,paste0("pif_omissions_",group,".rds")))
  for (name in names(pairs)) for (outcome in dimnames(pairs[[name]]$omitted)[[2]]) {
    tag <- paste(name,outcome)
    comparisons[[paste(group,tag)]] <- check_array(pairs[[name]]$omitted[,outcome,],
                   ref$paired[[tag]],group,tag,"paired omissions",5e-12,1e-13)
  }
}
test <- rbindlist(comparisons)
print(test[,.(n=sum(n),worst=max(max_abs),failed=sum(failures)),by=field])
write_precise(test,"verification/contacts/29p12_inputs.tsv")
write_comparisons(checks,"29p12.tsv")
if (any(test$failures)) {
  print(test[failures>0][1])
  stop("At least one intermediate failed verification")
}
