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
source("verification/chromatin/three_marks.R")
# Numerical tolerance is 1e-9 plus 1e-10 relative for aggregate
# logistic diagnostics. Keep all directional thresholds exact,
# every eligibility flag and all weight-support decisions.
diagnostic <- new("sensitivity_checks.tsv")
for (group in c("main","genes")) {
  file <- paste0("methyl_tri_",group,"_component_diagnostics.tsv")
  compare_tables(paste0("29re01_",group),diagnostic[population==group,!"population"],old(file),
                 "half",c("fraction_negative","rho"),atol=1e-14)
}
roles <- new("assay_roles.tsv")
summary <- list()
controls <- c("use_me1","held_me1","use_tri","held_tri","use_k","held_k")
thresholds <- list(logFC=0,FDR=.05,endpoint_fdr=.05,log2_adult_genotype=0,
              log2_early_genotype=0,use_me1=c(0,-.25,-.5),held_me1=c(0,-.25,-.5))
for (field in setdiff(controls,c("use_me1","held_me1"))) thresholds[[field]] <- c(-.2,-.1,0,.1,.2)
for (phase in c("initial","ub")) {
  prefix <- paste0("residue_",phase,"_")
  label <- paste0("29re_",phase,"_")
  keys <- record(replay,paste0(phase,"_terms.tsv"))
  compare_tables(paste0(label,"plan"),roles,keys[,!"terms"],c("split","rotation"))
  re_compare(paste0(label,"first"),paste0(prefix,"first_counts.tsv"),c("cut","arm"),character())
  for (tag in c("illustration.tsv.gz","sites.tsv.gz","genes.tsv")) {
    re_compare(paste0(label,sub("[.].*","",tag)),paste0(prefix,tag),"landmark",re_numeric,thresholds=thresholds)
  }
  name <- paste0(prefix,"support.tsv.gz")
  numeric <- setdiff(re_numeric(re_old(name)),c("split","rotation","n","n_held","n_held_sign","min_genic","total"))
  re_compare(paste0(label,"support"),name,c("cut","method","split","rotation","arm"),numeric,
             thresholds=list(effective=20,max_weight=.15,held_me1=0,held_tri=0,held_k=0))
  name <- paste0(prefix,"groups.tsv")
  variables <- setdiff(re_numeric(re_old(name)),c("across_sites","n_min","n_max","min_confirm","max_confirm"))
  re_compare(paste0(label,"groups"),name,c("cut","method","arm"),variables)
  name <- paste0(prefix,"failed.tsv")
  stopifnot(!nrow(new(name)),!nrow(re_old(name)),setequal(names(new(name)),names(re_old(name))))
  re_compare(paste0(label,"weights"),paste0(prefix,"weights.tsv.gz"),c("cut","method","landmark"),
         c("higher","lower"),atol=1e-10,rtol=0,thresholds=list(higher=0,lower=0))

  # Compare every pre-averaging mass and the exact target arm
  # before inspecting the resulting 144-rotation estimate.
  saved <- readRDS(file.path(out,paste0(prefix,"split_weights.rds")))
  stopifnot(length(saved)==nrow(keys))
  for (i in seq_along(saved)) {
    w <- saved[[i]]
    stopifnot(paste(w$terms,collapse=",")==keys$terms[i])
    for (cut in c("sign","nominal","twice")) {
      file <- paste0(paste(phase,cut,keys$split[i],keys$rotation[i],sep="_"),".bin")
      path <- file.path(replay,file)
      values <- matrix(readBin(path,"double",n=file.size(path)/8L,endian="little"),ncol=4L)
      a <- w$weights[[paste0(cut,"_adjusted")]]
      b <- w$weights[[paste0(cut,"_raw")]]
      enroll <- which(rowSums(b)>0)
      stopifnot(all(values[,1]==enroll),all((values[,2]==1)==(b[enroll,1]>0)),
                all((a>0)==(b>0)),!any(a<0),!any(b<0))
      gap <- max(abs(a[enroll,]-values[,3:4]))
      if (gap>1e-10) stop("Weight disagreement in ",file)
      summary[[length(summary)+1L]] <- data.table(phase,split=keys$split[i],rotation=keys$rotation[i],
                  cut,n=length(enroll),max_error=gap)
    }
  }
}
records <- rbindlist(summary)
print(records[,.(models=.N,selected=sum(n),error=max(max_error)),by=phase])
write_precise(records,"verification/chromatin/29re04_individual_weights.tsv")
cat("All eligibility and fit checks complete.\n")
