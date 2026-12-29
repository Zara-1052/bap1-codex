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
out <- "29_visibility/tables"
# Counts and membership are exact. The only continuous differences
# allowed here are first-stage weighting and independent linear-model
# arithmetic, bounded by 1e-9 on log2 scores and their limits.
for (name in c("counts.tsv.gz","checks.tsv","samples.tsv","effects.tsv")) {
  file <- paste0("within_mask_adult_",name)
  x <- new(file)
  y <- old(file)
  type <- sub("[.].*","",name)
  key <- switch(type,counts=c("panel","key"),checks=c("key","method"),
         samples=c("test","method","age","key"),effects=c("test","method","age"))
  vals <- switch(type,samples=c("high_per_kb","low_per_kb","log_ratio"),
          effects=setdiff(names(y),c(key,"df")),character())
  zero <- setNames(as.list(rep(0,length(vals))),vals)
  compare_tables(paste0("29v10_",type),x,y,key,vals,atol=1e-9,thresholds=zero)
}
arms <- new("gene_mask_weights.tsv.gz")
membership <- old("within_orientation_initial_weights.tsv.gz")
selected <- membership[mode=="map30" & area=="internal" & driver=="k36" & match=="sequence" & baseline=="none"]
me1 <- old("me1_within_initial_weights.tsv.gz")[mode=="map30" & area=="internal" & match=="position"]
genes <- old("coding_methyl_forms.tsv.gz")
markers <- old("marker_recovered.tsv.gz")
eligible <- genes$gene_bp>=100000 & genes$expressed
threshold <- quantile(genes$me1[eligible],c(.25,.75))
gene <- list(eligible & genes$me1>=threshold[2],eligible & genes$me1<=threshold[1])
reference_groups <- list(markers$class=="gain",markers$class=="other")
for (test_name in unique(arms$test)) {
  d <- arms[test==test_name]
  for (i in 1:2) {
    arm <- c("high","low")[i]
    supplied <- if (test_name=="k36") {
      selected[[arm]][match(d$key,as.character(selected$block))]
    } else if (test_name=="me1") {
      mass <- tapply(me1$weight/2,me1[[arm]],sum)
      as.numeric(mass[match(d$key,names(mass))])
    } else if (test_name=="gene_me1") {
      take <- gene[[i]]
      take[match(d$key,genes$id)]/sum(take)
    } else {
      take <- reference_groups[[i]]
      take[match(d$key,markers$id)]/sum(take)
    }
    supplied[is.na(supplied)] <- 0
    stopifnot(all((d[[arm]]>0)==(supplied>0)),max(abs(d[[arm]]-supplied))<1e-10)
  }
}
cat("All",nrow(arms),"unit-to-arm assignments and",nrow(new("within_mask_adult_counts.tsv.gz"))*16,
    "individual fragment counts checked.\n")
