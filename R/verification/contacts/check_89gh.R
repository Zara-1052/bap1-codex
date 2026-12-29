# Rscript verification/contacts/check_89gh.R from research/R
# Compare all retained and excluded predictions by individual key.
# Model estimates allow 1e-8 for propagation of a 1e-11 root tolerance.
# The saved summary has ten significant digits. Test signed errors,
# assignment counts and complete chromosome coverage without tolerance.
source("verification/contacts/compare.R")
path <- "89_kinetics/tables"
native <- "verification/contacts/iterations/89/first"
original <- "../investigations/kinetics/results"
read <- function(name,dir=path) fread(file.path(dir,name))
fold_keys <- c("early","late","test","fold","direction")
indices <- list(training=fold_keys,ineligible=c(fold_keys,"selection"),
                heldout_predictions=c(fold_keys,"selection","trained"),
                heldout=c("direction","selection","trained","metric"))
checks <- list()
for (stage in names(indices)) {
  file <- if (stage=="heldout_predictions") "heldout_predictions.tsv.gz" else paste0(stage,".tsv")
  output <- read(file)
  for (location in c(native,original)) {
    ref <- read(file,location)
    label <- paste(stage,basename(location))
    relative <- if (location==native) 0 else if(stage=="heldout") 5.1e-10 else 5.1e-12
    checks[[label]] <- check_columns(output,ref,label,indices[[stage]],tolerance=1e-8,relative=relative,
                                      exact=c("n","complete","within","peak_time"))
    sign_fields <- grep("error|err|resid|wt_change|_normal$|_mutant$",names(ref),value=TRUE)
    if (length(sign_fields)) {
      decisions <- function(z) z[,lapply(.SD,sign),.SDcols=sign_fields,by=eval(indices[[stage]])]
      checks[[paste(label,"sign")]] <- check_columns(decisions(output),decisions(ref),
            paste(label,"sign"),indices[[stage]])
    }
  }
}

# Independently reconstitute every training and evaluation sex's starting
# and ending measurements. Use the original zero-based offset formulas,
# sum over the stated chromosomes and check that sample IDs never cross.
measurements <- read("prediction_inputs.tsv.gz")
library_ids <- read("libraries.tsv","../investigations/acquisition/results")
by_chr <- read("composition_chrom.tsv.gz",original)[selection %in% measurements$selection]
by_chr[,number:=match(chrom,paste0("chr",1:19))-1L]
labels <- c("P12_ctrl","P12_mut","adult_ctrl","adult_mut")
actual <- list()
for (f in 0:4) for (gender in c("F","M")) for (role in c("target","training")) {
  sex <- if(role=="target") gender else setdiff(c("F","M"),gender)
  subset <- if (role=="target") by_chr[number%%5L==f] else
    by_chr[number%%5L!=f & selection=="at_least_20"]
  subset <- subset[library_ids$sex[offset+1]==if(sex=="F") "female" else "male"]
  expected <- subset[,.(M=sum(mc)/sum(n),H=sum(hmc)/sum(n),n=sum(n)),
       by=.(early,late,direction,selection,offset)]
  expected[,U:=100-(M+H)]
  expected[,stage:=labels[1L+offset%/%4L]]
  expected[,sample_id:=library_ids$sample_id[offset+1L]]
  expected[,sex:=..sex]
  wanted <- ifelse(expected$stage %in% labels[1:2],2L-expected$early,2L-expected$late)+
    4L*(match(expected$stage,labels)-1L)+2L*(sex=="M")
  stopifnot(all(wanted==expected$offset))
  actual[[length(actual)+1]] <- data.table(expected,role=role,fold=f,test=gender)
}
keys <- c(fold_keys,"role","selection","offset")
checks$inputs <- check_columns(measurements,rbindlist(actual),"independent training and target pools",
                              keys,tolerance=1e-9,exact="n")

# Check weighted errors of each assignment from the individual predictions
# saved before rounding. No partial five-fold test can contribute.
predicted <- read("heldout_predictions.tsv.gz",native)
summary_keys <- c("early","late","test","direction","selection","trained")
records <- list()
for (metric_name in c("h","m","t")) {
  measures <- c("observed","stage","linear","wt_change","predicted","error","linear_error")
  columns <- paste(metric_name,measures,sep="_")
  tmp <- predicted[,{
    x <- as.matrix(.SD)
    if (length(fold)==5L) {
      weighted <- as.numeric(crossprod(n,cbind(x,abs(x[,6:7]))))/sum(n)
      as.list(setNames(c(weighted,sum(n)),c(measures,"error_mae","linear_error_mae","windows")))
    }
  },by=summary_keys,.SDcols=columns]
  tmp[,metric:=metric_name]
  records[[metric_name]] <- tmp
}
checks$split <- check_columns(read("assignment_errors.tsv.gz"),rbindlist(records),
   "individual assignment aggregation",c(summary_keys,"metric"),tolerance=1e-8,exact="windows")
write_comparisons(checks,"89gh.tsv")
