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
source("verification/chromatin/compare_29s.R")
site_key <- c("landmark","region","split")
x <- new("side_nomination.tsv.gz")
y <- old("side_nomination.tsv.gz")
compare_tables("29s07_full",x,y,site_key,c("weight","chosen","validation"),
       atol=2e-10,rtol=5e-10,thresholds=list(validation=0,weight=0))
text <- new("side_nomination_10g.tsv.gz")
# The archived print precision is 10 significant digits. All
# rounded differences including logistic-fit last digits are saved.
setorderv(text,site_key)
setorderv(y,site_key)
stopifnot(identical(text$landmark,y$landmark))
changes <- cbind(text[,..site_key],fresh=text$weight,archived=y$weight)
changes <- changes[fresh!=archived]
write_precise(changes,"verification/chromatin/fields/29s07_rounding.tsv")
cat(nrow(changes),"printed weight differences\n")
compare_tables("29s07_printed",text,y,site_key,"weight",atol=2e-10,thresholds=list(weight=0))
dir <- Sys.getenv("BAP1_SIDE_SITES")
slopes <- c("early_d","early_A","early_B","adult_d","adult_A","adult_B")
for (mode in c("plot","map30","unique","mono")) {
  z <- readRDS(file.path(out,paste0("direction_",mode,".rds")))
  r <- record(dir,paste0(mode,".tsv.gz"))
  z[,age_change:=adult_d-early_d]
  r[,age_change:=adult_d-early_d]
  fields <- c(slopes,"age_change")
  compare_tables(paste0("29s08_",mode,"_direction"),z,r,site_key,fields,atol=1e-12,
                 thresholds=setNames(as.list(rep(0,length(fields))),fields))
}
measures <- c("chosen","chosen_weighted","held","held_weighted","ess","mean","median",
    "q10","q90","weighted_mean","weighted_negative","weighted_negative_halves",
    "weighted_positive_halves","weighted_positive")
for (method in c("plot","raw")) {
  base <- paste0("side_",method)
  side_check(paste0("29s08_",method,"_summary"),paste0(base,"_occurrence.tsv.gz"),
      c("region","split","mode","age","subset"),measures=measures,signs=c("mean","weighted_mean"))
  side_check(paste0("29s08_",method,"_example"),paste0(base,"_example.tsv.gz"),
      c("mode",site_key),measures=c(slopes,"weight","chosen","validation"),signs=slopes)
  side_check(paste0("29s08_",method,"_repeat"),paste0(base,"_repeatability.tsv.gz"),
      c("mode","region","landmark"),measures="average",signs="average")
}
prior <- new("side_support.tsv.gz")[driver=="k36me2" & model=="local" & frac==.25,
                .(region,split,adult,early)]
check <- new("side_plot_occurrence.tsv.gz")[subset=="all"]
z <- merge(check,prior,by=c("region","split"))
err <- abs(z$weighted_mean-ifelse(z$age=="adult",z$adult,z$early))
cat("Original plot comparison",length(err),"weighted effects, maximum error",max(err),"\n")
stopifnot(nrow(z)==nrow(check),all(err<1e-6))

