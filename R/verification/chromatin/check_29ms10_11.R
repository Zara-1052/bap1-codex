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
source("verification/chromatin/compare_29ms.R")
source("29_marker_signals/match_k36.R")
folder <- file.path(marker_replay,"forecast")
design <- record(folder,"fits.tsv")[family=="solve"]
d <- marker_profiles()
original <- readRDS(file.path(marker_root,"initial_comparison.rds"))
previous <- old("timing_weights.tsv.gz")[population=="primary" & rule=="base"]
i <- match(d$landmark,previous$landmark)
compare_tables("29ms10_original",data.table(landmark=d$landmark,upper=original$weights[,1L],
     lower=original$weights[,2L]),previous[i,.(landmark,upper,lower)],"landmark",
     c("upper","lower"),atol=2e-10,thresholds=list(upper=0,lower=0))
sample <- record(marker_root,"initial_me3.tsv")
prior <- old("timing_raw_libraries.tsv.gz")[mode=="map30" & rule=="base" & population=="primary" &
                    region=="local" & summary=="ratio" & stage=="P12"]
compare_tables("29ms10_P12",sample,prior[,.(key=sample,condition,rep,high=upper,low=lower,ratio=contrast)],
               "key",c("high","low","ratio"),atol=2e-10)
lines <- readLines("../investigations/polycomb/logs/me1_preflight.log")
logged <- as.numeric(sub("P12 ratio contrast ([^ ]+).*","\\1",grep("^P12 ratio contrast",lines,value=TRUE)))
confirmed <- as.numeric(sub("^K36 confirmation ","",grep("^K36 confirmation",lines,value=TRUE)))
stopifnot(length(logged)==1L,length(confirmed)==1L,abs(confirmed-mean(original$support$reserved))<2e-10,
          abs(mean(sample$ratio[5:8]-sample$ratio[1:4])-logged)<2e-10)
assignments <- list()
for (label in c("me1","normal")) {
  out <- if (label=="me1") marker_compare_root else file.path(marker_compare_root,"extension")
  reference <- if (label=="me1") archive else folder
  prefix <- paste0("conditional_me1_",label,"_")
  id <- paste0("29ms11_",label,"_")
  membership <- readRDS(file.path(out,paste0(prefix,"membership.rds")))
  selected <- design[source==label]
  stopifnot(nrow(selected)==36L*length(membership))
  for (i in seq_len(nrow(selected))) {
    z <- selected[i]
    pick <- membership[[z$match]][[z$split+1L]]
    assignments[[length(assignments)+1L]] <- verify_marker_pick(pick,z,folder)
  }
  side_check(paste0(id,"support"),paste0(prefix,"support.tsv"),c("tag","split"),
       c("upper_n","lower_n"),c("selected","reserved","RNA_held"))
  side_check(paste0(id,"weights"),paste0(prefix,"weights.tsv.gz"),c("tag","landmark"),
           signs=c("high","low"),rtol=0)
  name <- paste0(prefix,"unsupported.tsv")
  compare_tables(paste0(id,"failed"),new(name),old(name),c("tag","split"))
  key <- c("label","selection","match","statistic")
  side_check(paste0(id,"samples"),paste0(prefix,"samples.tsv.gz"),c(key,"stage","key"),
             c("n_splits","rep"),"contrast")
  side_check(paste0(id,"effects"),paste0(prefix,"effects.tsv"),key,c("n_splits","p12_n","adult_n"),
         c(effect_limits,chromosome_limits,"RNA_held","K36_change","held_change","k36_held"))
  side_signs(paste0(id,"effects"),paste0(prefix,"effects.tsv"),key,c("training_first","training_change","H3K27ac","H2Aub"),
         function(d,q) switch(q,training_first=d$match %in% c("first","both"),
                training_change=d$match %in% c("change","both"),TRUE))
}
verify_marker_series(assignments,"29ms11")
