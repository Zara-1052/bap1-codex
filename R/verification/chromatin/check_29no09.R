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
source("29_normal_reference/age_matching.R")
out <- normal_root
replay <- Sys.getenv("BAP1_NORMAL_CHECK")
proof <- "verification/chromatin"
attempts <- readRDS(file.path(out,"quarter_assignments.rds"))
panels <- readRDS(file.path(out,"population_profiles.rds"))
benchmark <- record(replay,"attempts.tsv")
key <- c("population","scale","rule","P12","P94")
stopifnot(length(attempts)==nrow(benchmark),!anyDuplicated(benchmark,by=key))
# Check the identity of all receiving positions, the cutoffs
# and unstandardized columns before judging solver behavior.
for (population in c("long","sites")) {
  d <- measurement_group(population)
  basic <- baseline_features(population,d)
  panel <- panels[[population]]
  records <- list()
  for (x in attempts) {
    tag <- x$tag
    if (tag$population!=population) next
    i <- benchmark[tag,on=key,which=TRUE]
    stopifnot(length(i)==1L,!is.na(i))
    expected <- benchmark[i]
    path <- file.path(replay,as.character(expected$index))
    n <- length(x$positions)
    rows <- readBin(paste0(path,".index"),integer(),n=n+1L,size=4L,endian="little")+1L
    case <- readBin(paste0(path,".case"),integer(),n=n+1L,size=1L)
    stopifnot(length(rows)==n,length(case)==n,all(case==x$case),all(rows==x$positions),
              tag$n_high==expected$n_high,tag$n_low==expected$n_low)
    cuts <- max(abs(c(tag$lower,tag$upper)-c(expected$lower,expected$upper)))
    y <- panel$levels[[tag$scale]]
    mat <- quarter_design(basic,y,tag$rule,3L-tag$P94)[x$positions,,drop=FALSE]
    stopifnot(identical(colnames(mat),x$terms))
    design <- readBin(paste0(path,".design"),numeric(),n=length(mat)+1L,endian="little")
    fields <- if (is.na(expected$fields)) "" else expected$fields
    stopifnot(length(design)==length(mat),identical(paste(colnames(mat),collapse=","),fields))
    design_error <- max(c(0,abs(design-as.vector(t(mat)))))
    mass <- paste0(path,".weights")
    # These are weights before the minimum ESS and maximum
    # mass check. Some such fits have no admissible estimate.
    included <- !is.null(x$weights)
    success <- FALSE
    weight_error <- NA_real_
    if (file.exists(mass)) {
      target <- readBin(mass,numeric(),n=2L*n+1L,endian="little")
      stopifnot(length(target)==2L*n)
      target <- matrix(target,n,byrow=TRUE)
      success <- min(1/colSums(target^2))>=20 && max(target)<=.15
      if (included) weight_error <- max(abs(x$weights-target))
    }
    records[[length(records)+1L]] <- cbind(tag,n_rows=n,terms=ncol(mat),different=sum(design!=as.vector(t(mat))),
           cuts_error=cuts,largest_design_error=design_error,accepted=included,prior=success,
           largest_mass_error=weight_error)
  }
  result <- rbindlist(records)
  write_precise(result,file.path(proof,paste0("29no09_",population,".tsv")))
  print(result[,.(fits=.N,sites=sum(n_rows),cells=sum(n_rows*terms),changed=sum(different),
     cut=max(cuts_error),design=max(largest_design_error),mass=max(largest_mass_error,na.rm=TRUE),
     accepted=sum(accepted),decisions=sum(accepted!=prior))])
  stopifnot(all(result$accepted==result$prior),max(result$cuts_error)<1e-12,
        max(result$largest_design_error)<1e-10,max(result$largest_mass_error,na.rm=TRUE)<1e-9)
}
ref <- old("normal_matched_support.tsv")
values <- setdiff(names(ref),c(key,"n_high","n_low","features"))
compare_tables("29no09_support",new("normal_matched_support.tsv"),ref,key,values,1e-8,1e-10,
        thresholds=list(high_ess=20,low_ess=20,max_weight=.15,max_smd=1e-5))
prior <- old("normal_matched_unsupported.tsv")
native <- new("normal_matched_unsupported.tsv")
compare_tables("29no09_unsupported",native[,!"why"],prior[,!"why"],key,c("lower","upper"),1e-12)
messages <- merge(native,prior,by=key,suffixes=c("_R","_source"))
different <- messages[why_R!=why_source]
print(different[,.(population,scale,rule,P12,P94,why_R,why_source)])
write_precise(messages,file.path(proof,"29no09_failure_diagnoses.tsv"))

