# verification/chromatin/check_27jl.R
# Compare stages without fitting to the reference. Exact group/row keys,
# positive-weight supports, signs outside forced-zero imbalances and the
# event/draw decisions. For unpenalized logit fits require <=1e-10
# absolute weight error, <=1e-9 for balanced effects plus 1e-10 relative
# for ESS and the derived scales. The source R effect check used 1e-7.
# Working directory: research/R
# Rscript verification/chromatin/check_27jl.R
source("verification/chromatin/compare_tables.R")
# For the separately exercised one-pair contingency use the isolated
# 13-source reproduction from replay_27x.py. Preserve the default labels.
coverage <- as.integer(Sys.getenv("BAP1_CONWAY_COVERAGE", "14"))
stopifnot(coverage %in% c(13L, 14L))
tag <- if (coverage == 13L) "27x_" else "27_"
root <- if (coverage == 13L) "27_esc/tables/thirteen" else "27_esc/tables"
ref <- "../investigations/polycomb/results"
if (coverage == 13L) {
  test <- Sys.getenv("BAP1_ESC_13_REPLAY")
  stopifnot(nzchar(test), dir.exists(test))
  ref <- file.path(test, "study/results")
}
design <- c("phase","width","mode","selection","model")
split_keys <- c(design,"split")
signals <- c("estimate","chr_low","chr_high","min_delete","max_delete")
all_effects <- list()
for (version in c("50_all","25_all","100_all","50_distinct")) {
  prefix <- paste0("conway_ev_",version,"_")
  resources <- function(folder,file) {
    key <- paste0(prefix,file)
    list(fresh=fread(file.path(root,folder,key),na.strings=c("NA","")),
         old=fread(file.path(ref,key),na.strings=c("NA","")))
  }
  a <- resources("selection","assignments.tsv")
  numeric_fields <- c("cut1","cut3","ess_high","ess_low","max_smd","selection_contrast",
                      "repeat","ub_change","check_correlation")
  compare_tables(paste0(tag,version,"_fits"),a$fresh,a$old,split_keys,numeric_fields,1e-9,1e-10,
                 list(cut1=0,cut3=0,ess_high=20,ess_low=20,max_smd=1e-5,"repeat"=0,check_correlation=0))
  masked <- fread(file.path(root,"selection",paste0(prefix,"eligibility.tsv.gz")))
  saturated <- masked[p<1e-12 | p>1-1e-12]
  cat(version,nrow(saturated),"extreme fitted probabilities, zero total weight",sum(masked$high+masked$low==0),"\n")
  if (nrow(saturated)) print(saturated[,.(selection,model,split,row,arm,p,high,low)])
  for (name in c("sites",if(version=="50_all") "all_weights")) {
    x <- resources("selection",paste0(name,".tsv.gz"))
    compare_tables(paste0(tag,version,"_",name),x$fresh,x$old,c(split_keys,"row"),c("high","low"),1e-10,
                 thresholds=list(high=0,low=0))
  }
  no_support <- resources("effects","unsupported.tsv")
  stopifnot(nrow(no_support$fresh)==0L,nrow(no_support$old)==0L)
  sample <- resources("effects","samples.tsv.gz")
  keys <- c(design,"population","summary","gsm")
  compare_tables(paste0(tag,version,"_samples"),sample$fresh,sample$old,keys,c("high","low","contrast"),1e-9,1e-10)
  effect <- resources("effects","effects.tsv.gz")
  key <- c(design,"population","summary","mark","contrast")
  compare_tables(paste0(tag,version,"_effects"),effect$fresh,effect$old,key,
                 c("ess_upper","ess_lower","mass_upper","mass_lower",signals),1e-9,1e-10)
  both <- merge(effect$fresh,effect$old,by=key,suffixes=c("_new","_old"))
  # The matched quantities include the ub responses used as balance
  # constraints, along with input coverage in the input and initial fits.
  # Their theoretical expectation under that design is
  # numerically zero for every scale. Count every sign difference.
  for (field in signals) {
    before <- both[[paste0(field,"_old")]]
    after <- both[[paste0(field,"_new")]]
    ix <- which(sign(after)!=sign(before))
    if (length(ix)) {
      differences <- cbind(both[ix,..key],field,before=before[ix],after=after[ix])
      all_effects[[paste(version,field)]] <- differences
    }
  }
}
flips <- rbindlist(all_effects,use.names=TRUE)
if (nrow(flips)) {
  fwrite(flips,file.path("verification/chromatin",paste0(tag,"constraint_signs.tsv")),sep="\t")
  print(flips[,.(n=.N,max_abs=max(abs(before),abs(after))),by=.(mark,summary,field)])
  stopifnot(all(flips$mark=="ub" | (flips$mark=="input" & flips$model %in% c("input","initial"))),all(!flips$model %in% c("raw","no_ub")),
            max(abs(flips$after),abs(flips$before))<1e-9)
}
for (file in c("group_effects.tsv","group_libraries.tsv.gz","group_events.tsv")) {
  name <- paste0("conway_ev_",file)
  old <- fread(file.path(ref,name),na.strings=c("NA",""))
  fresh <- fread(file.path(root,"arms",name),na.strings=c("NA",""))
  key <- c("selection","model","scale")
  if(file=="group_events.tsv") {
    check <- c("rate_high","rate_low","diff","chr_low","chr_high","ratio","ratio_low","ratio_high")
    key <- c(key,"contrast","measure")
  } else if(file=="group_effects.tsv") {
    check <- c("estimate","chr_low","chr_high","effective","high_minus_low","diff_chr_low","diff_chr_high")
    key <- c(key,"mark","contrast","group")
  } else {
    check <- c("high_log2","low_log2","difference")
    key <- c(key,"gsm")
  }
  compare_tables(paste0(tag,sub("[.].*","",file)),fresh,old,key,check,1e-9,1e-10)
}
cat("All assignments, positive-weight indicators, event counts and reported draw support checked\n")
for (table in c("conway_trim_regions.tsv.gz","conway_ev_mask_support.tsv","conway_ev_mask_effects.tsv")) {
  old <- fread(file.path(ref,table))
  out <- fread(file.path(root,"telomeres",table))
  if (grepl("regions",table)) {
    fields <- c("chrom","start","end","row")
    values <- character()
  } else if (grepl("support",table)) {
    fields <- c("selection","model")
    values <- c("retained_fraction_high","retained_fraction_low","effective_high","effective_low")
  } else {
    fields <- c("selection","model","area","summary","assay","outcome","reference")
    values <- c("estimate","low","high","min_delete","max_delete")
    both <- merge(out,old,by=fields,suffixes=c("_new","_old"))
    changes <- both[sign(estimate_new)!=sign(estimate_old)]
    fwrite(changes,file.path("verification/chromatin",paste0(tag,"repeat_signs.tsv")),sep="\t")
    stopifnot(all(changes$assay=="ub"),all(changes$area=="all"),max(abs(changes$estimate_new),abs(changes$estimate_old))<1e-9)
    cat(nrow(changes),"changed signs at forced zero ub estimates after table roundtrip\n")
  }
  compare_tables(paste0(tag,sub("[.].*","",table)),out,old,fields,values,1e-9,1e-10)
}
