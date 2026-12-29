# Rscript verification/contacts/check_89bc.R from research/R
# Original endpoint inputs are 13 digit sums. Allow 1e-9 point cumulative
# error in a library mean after subtraction and the inverse with condition
# number <1.2. A saved endpoint has 11 significant digits. Compare support
# and all assignments exactly, error matrix entries within 1e-14.
source("verification/contacts/compare.R")
path <- "89_kinetics/tables"
native <- "verification/contacts/iterations/89/first"
reference <- "../investigations/kinetics/results"
read <- function(file,root=path) fread(file.path(root,file),na.strings="NA")
checks <- list()
endpoints <- read("endpoints.tsv")
for(folder in c(native,reference)) {
  checks[[folder]] <- check_columns(endpoints,read("endpoints.tsv",folder),
    paste(basename(folder),"endpoints"),c("direction","selection","stage"),
    tolerance=1e-9,relative=6e-11,exact=c("n_min","n_max"))
}
parameters <- read("matrices.tsv")
checks$parameters <- check_columns(parameters,read("matrices.tsv",native),"all transfer coefficients",
  c("version","offset","source"),tolerance=1e-14)
checks$rates <- check_columns(read("calibration_rates.tsv","47_progression/tables"),
  read("calibration_rates.tsv","../investigations/progression/results"),
  "all control rates","sample_id",tolerance=1e-14,exact=c("batch","lambda_reads"))
p <- read("pool_means.tsv.gz")
states <- read("states.tsv.gz")
keys <- c("direction","selection","early","late","offset","omit")
checks$states <- check_columns(states,read("states.tsv.gz",native),"all state allocations",
                              c(keys,"version"),tolerance=1e-9)

# Directly discard each chromosome from the original input. This checks
# omission labels and denominators independently of subtraction.
original <- read("composition_chrom.tsv.gz",reference)
columns <- c("n","mc","hmc","total","unresolved","mean_depth")
ref <- rbindlist(lapply(c("full",paste0("chr",1:19)),function(label) {
  v <- original[chrom!=label,lapply(.SD,sum),by=.(direction,selection,early,late,offset),.SDcols=columns]
  for(name in columns[-1]) set(v,j=name,value=v[[name]]/v$n)
  v[,omit:=label]
}))
libraries <- read("libraries.tsv","../investigations/acquisition/results")
ref[,sample_id:=libraries$sample_id[offset+1]]
ref[,sex:=substr(toupper(libraries$sex[offset+1]),1,1)]
ref[,stage:=paste(libraries$stage[offset+1],
                       ifelse(libraries$condition[offset+1]=="control","ctrl","mut"),sep="_")]
checks$omitted <- check_columns(p,ref,"disjoint pool means",keys,tolerance=1e-9,exact="n")
eligibility <- read("support.tsv")
inventory <- read("all_selections.tsv",native)[,.(n=sum(n)),by=.(direction,selection,early,late)]
ranges <- inventory[,.(assignments=sum(n>0),n_min=min(n),n_max=max(n)),by=.(direction,selection)]
ranges[,omission_min:=0L]
minima <- ref[omit!="full",.(minimum=min(n)),by=.(direction,selection)]
ranges[minima,on=c("direction","selection"),omission_min:=i.minimum]
ranges[,status:=ifelse(n_max==0,"absent in all assignments","eligible")]
stopifnot(all(ranges[status=="eligible",omission_min] >= 20))
checks$eligibility <- check_columns(eligibility,ranges,"full and omitted eligibility",c("direction","selection"))
write_comparisons(checks,"89bc.tsv")
