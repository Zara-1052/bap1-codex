source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("29_normal_reference/age_measurements.R")
out <- normal_root
root <- Sys.getenv("BAP1_NORMAL_CHECK")
proof <- "verification/chromatin"
panels <- readRDS(file.path(out,"population_profiles.rds"))
covariances <- readRDS(file.path(out,"projection_covariances.rds"))
compare_tables("29no05_samples",new("normal_course_sources.tsv"),old("normal_course_sources.tsv"),"key")
# Raw counts and rates use exactly the same operation order.
# Rank entries are exact. Allow up to 1e-10 absolute for signed
# logs, centered levels, covariances and individual slopes, and
# 1e-8 for intervals. All eligibility and threshold decisions match.
read_matrix <- function(path,x,count=FALSE) {
  n <- length(x)
  y <- if (count) readBin(path,integer(),n=n+1L,size=4L,endian="little") else
                     readBin(path,numeric(),n=n+1L,size=8L,endian="little")
  stopifnot(length(y)==n)
  matrix(y,nrow(x),byrow=TRUE)
}
diagnostic <- function(path,x,kind,tolerance) {
  y <- read_matrix(file.path(root,path),x,kind=="counts")
  gap <- abs(x-y)
  where <- arrayInd(which.max(gap),dim(x))
  data.table(file=path,kind,n=length(x),different=sum(x!=y),largest=max(gap),
    first_axis=where[1,1],second_axis=where[1,2],outside=sum(gap>tolerance),signs=sum(sign(x)!=sign(y)))
}
check <- list()
for (label in c("all","interior","sites")) {
  raw <- normal_counts(label)
  scope <- switch(label,all="genes",interior="blocks",sites="sites")
  for (name in assays) {
    key <- file.path(paste0(scope,"_",name,"."))
    check[[length(check)+1L]] <- diagnostic(paste0(key,"counts"),raw$count[[name]],"counts",0)
    check[[length(check)+1L]] <- diagnostic(paste0(key,"rate"),raw$rate[[name]],"rates",0)
  }
}
for (group in names(panels)) {
  result <- panels[[group]]
  roster <- record(root,paste0(group,".tsv.gz"))
  keys <- setdiff(names(roster),"weight")
  stopifnot(all(vapply(keys,function(name)all(result$records[[name]]==roster[[name]]),TRUE)),
            max(abs(result$w-roster$weight))<1e-12)
  for (scale in normal_scales) {
    stem <- paste0(group,"_",scale)
    for (name in assays) {
      path <- paste0(stem,"_",name,".levels")
      value <- result$levels[[scale]][[name]]
      check[[length(check)+1L]] <- diagnostic(path,value,scale,if (scale=="rank")0 else 1e-10)
    }
    for (omit in c("none",chromosome_order)) {
      matrix <- covariances[[stem]][[omit]]
      check[[length(check)+1L]] <- diagnostic(paste0(stem,"_",omit,".cov"),matrix,"covariance",1e-10)
    }
  }
}
summary <- rbindlist(check)
write_precise(summary,file.path(proof,"29no05_08_levels.tsv"))
print(summary[,.(n=sum(n),different=sum(different),outside=sum(outside),worst=max(largest),signs=sum(signs)),by=kind])
stopifnot(sum(summary$outside)==0L)
field_key <- c("population","mode","assignment")
id <- c(field_key,"method","term")
check_table <- function(name,keys,measures,limits=list(),atol=1e-10) {
  file <- paste0("normal_course_",name)
  compare_tables(paste0("29no_",sub("[.].*","",name)),new(file),old(file),keys,measures,atol,0,limits)
}
check_table("sites.tsv.gz",c("population","id","block","landmark"),c("weight",paste0("change_",assays),paste0("initial_",assays)))
check_table("diagnostics.tsv",c(field_key,"method","omit"),
      c("var_D","var_L","cov_DL","cross_repeat","age_endpoint_cor","condition_scaled","min_eigen"),
      list(min_eigen=1e-10,var_D=1e-10,condition_scaled=100))
check_table("correlation.tsv",field_key,c("corr","sd_normal","sd_genotype"),list(corr=0))
check_table("omissions.tsv.gz",c(id,"omit"),"estimate",list(estimate=0))
check_table("samples.tsv.gz",c(id,"sample"),"coefficient",list(coefficient=0))
check_table("unsupported.tsv",id,character())
effects <- c("estimate","variance","low","high","chr_low","chr_high","min_omission","max_omission","P63","P78")
check_table("effects.tsv",id,effects,setNames(rep(list(0),length(effects)),effects),1e-8)

