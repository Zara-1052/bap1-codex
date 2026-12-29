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
out <- "29_normal_reference/tables"
proof <- "verification/chromatin"
# Keep the reason given by the earlier solver in addition to the
# native R warning. All attempted populations, splits and exclusions
# must be exact. For severe imbalances check the actual magnitude.
id <- c("population","scale","rule","P12","P94")
diagnosis <- new("rejection_diagnostics.tsv")
rejected <- old("normal_matched_unsupported.tsv")
compare <- merge(diagnosis,rejected,by=id)
compare[,original:=fcase(startsWith(why,"Perfect"),"separation",
      startsWith(why,"weighted"),"imbalance",startsWith(why,"Effective"),"concentration",
      default="unknown")]
compare[,native_diagnosis:=fcase(startsWith(native,"Perfect"),"separation",
      startsWith(native,"weighted"),"imbalance",startsWith(native,"Effective"),"concentration",
      default="unknown")]
compare[,source_smd:=as.numeric(ifelse(original=="imbalance",sub("^.* ","",why),NA_character_))]
compare[,smd_error:=abs(source_smd-max_smd)]
write_precise(compare,file.path(proof,"29no09b_solver.tsv"))
print(compare[,.(n=.N),by=.(native_diagnosis,reason,original)])
print(compare[original=="imbalance",.(rule,P12,P94,source_smd,max_smd,smd_error)])
stopifnot(nrow(compare)==nrow(rejected),!anyDuplicated(compare,by=id),all(compare$original==compare$reason),
      max(compare$smd_error,na.rm=TRUE)<1e-10)

# The complete accepted sets must have identical nonzero support,
# including overlapping arms. Library values and model contrasts
# use 1e-8 and masses 1e-9 as in 29no09. Exact event counts and
# signs at the reported decision boundaries remain mandatory.
name <- function(s)paste0("normal_matched_",s)
check <- function(s,keys,terms,thresholds=list(),tolerance=1e-8,relative=0) {
   file <- name(s)
   compare_tables(paste0("29no_matched_",sub("[.].*","",s)),new(file),old(file),
                  keys,terms,tolerance,relative,thresholds)
}
key <- c("population","scale","rule","held_me1")
labels <- c(key,"comparison","outcome")
limits <- c("estimate","low","high","chr_low","chr_high","unpaired_low","unpaired_high")
check("effects.tsv",labels,c(limits,"variance","df","first","second"),setNames(rep(list(0),length(limits)),limits))
check("samples.tsv.gz",c(labels,"sample"),"contrast")
check("rna.tsv",c(key,"age"),c("estimate","low","high","chr_low","chr_high","adjusted_deseq"),
     list(estimate=0,low=0,high=0,chr_low=0,chr_high=0))
check("rna_libraries.tsv.gz",c(key,"public_name"),"contrast")
file <- name("weights.tsv.gz")
result <- new(file)
reference_table <- old(file)
w <- c("upper","lower")
keys <- c(key,"landmark")
cols <- c(keys,w)
compare_tables("29no_matched_mass",result[,..cols],reference_table[,..cols],keys,w,1e-9,0,list(upper=0,lower=0))
values <- c("me1","q_me1","adult","q_adult","adult_lfc","adult_q","hidden")
compare_tables("29no_matched_inputs",result[,!w,with=FALSE],reference_table[,!w,with=FALSE],keys,
       values,1e-8,0,list(me1=0,q_me1=.05,adult=0,q_adult=.05,adult_lfc=0,adult_q=.05))
fields <- c(paste0(rep(c("high_","low_"),each=4L),c("ess","event_ess","fraction","max_event_fraction")),
      "diff","min_without","max_without","ratio","chr_diff_low","chr_diff_high","ratio_low","ratio_high")
check("events.tsv",c(key,"event"),fields,
       list(diff=0,ratio=1,chr_diff_low=0,chr_diff_high=0,ratio_low=1,ratio_high=1),1e-8,1e-10)

