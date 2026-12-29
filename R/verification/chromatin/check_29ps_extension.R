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
out <- "29_coding/tables/extension"
prior <- Sys.getenv("BAP1_POSITION_REPLAY")
proof <- "verification/chromatin"
# Reuse 29c15-18 and 29c28 bounds. All IDs, split roles,
# direction counts, exclusions and presence decisions exact.
# 1e-10 for probabilities, 1e-8 for covariate balance, 2e-9
# for fitted terms. Preserve near-zero changes separately.
traces <- list()
check <- function(part,keys,continuous,suffix=".tsv",tolerance=2e-9,relative=1e-10,
                  labels=character(),thresholds=list()) {
  file <- paste0(prefix,part,suffix)
  x <- new(file,chars=labels)
  y <- record(folder,file,chars=labels)
  if (is.function(continuous)) continuous <- continuous(y)
  compare_tables(paste0("29ps_",prefix,part),x,y,keys,continuous,tolerance,relative,thresholds=thresholds)
  if (part=="effects") {
     both <- merge(x,y,by=keys,suffixes=c("_R","_replay"))
     for (field in intersect(continuous,c("estimate","low","high","chr_low","chr_high","unpaired_low","unpaired_high"))) {
       a <- both[[paste0(field,"_R")]]
       b <- both[[paste0(field,"_replay")]]
       i <- which(sign(a)!=sign(b))
       if (length(i)) traces[[length(traces)+1L]] <<- cbind(both[i,..keys],module=prefix,
                   field=field,current=a[i],source=b[i])
     }
  }
}
orientation <- c("mode","area","driver","match","baseline")
me1 <- c("mode","area","nomination","match","baseline")
terms <- c("measure","readout")
continuous <- function(t) setdiff(names(t)[vapply(t,is.numeric,TRUE)],c("n_per_condition","features",
     "block","n","held_greater","held_equal","adult_lower","n_nearer","tie_high","tie_low",
     "genes","any_zero","n_control","n_mutant","split"))
for (stage in c("normal","ub","all")) {
  for (family in c("me1_within","within_orientation")) {
    folder <- if (stage!="all") file.path(prior,paste0("block_",stage)) else
       file.path(Sys.getenv(if (family=="me1_within") "BAP1_MP_REPLAY" else "BAP1_TRI_REPLAY"),"all")
    prefix <- paste0(family,"_",stage,"_")
    if (family=="me1_within") {
      check("depth",c("mode","key","assay","area"),c("mean","p10","p90"),tolerance=2e-12)
      check("data","block",function(t)names(t)[vapply(t,is.double,TRUE)],".tsv.gz",2e-12)
      check("weights",c(me1,"id"),"weight",".tsv.gz",1e-10,thresholds=list(weight=0))
      check("support",me1,function(t)setdiff(names(t),c(me1,"n","n5","median_distance","tie_high","tie_low",
         grep("_(positive|negative|zero)$",names(t),value=TRUE))),tolerance=1e-8,thresholds=list(effective=100,max_smd=1e-5))
      check("unsupported",me1,character())
      key <- c(me1,terms)
    } else {
      check("pairs",c(orientation,"split","id"),c("weight","selected_gap","held_gap"),".tsv.gz",1e-10,
            thresholds=list(weight=0,selected_gap=0,held_gap=0))
      check("weights",c(orientation,"block","id","nomination"),c("high","low"),".tsv.gz",1e-10,
            thresholds=list(high=0,low=0))
      check("support",c(orientation,"split"),continuous,".tsv.gz",1e-8,
            thresholds=list(assigned=0,ess=100,smd=1e-5))
      check("summary",orientation,c("min_ess","maximum_smd","assignment","held","held_min","held_max",
         "held_rate","gap","adult_lower_rate"),tolerance=1e-8,thresholds=list(min_ess=100,maximum_smd=1e-5))
      check("failures",c(orientation,"split"),character())
      key <- c(orientation,"nomination",terms)
    }
    check("samples",c(key,"key"),c("high_signal","low_signal","log_contrast"),".tsv.gz",labels="collection")
    check("effects",key,continuous)
  }
  if (stage=="normal") next
  folder <- if (stage=="all") file.path(prior,"all") else file.path(prior,"block_ub")
  prefix <- paste0("within_adjusted_",stage,"_")
  core <- c("balance","baseline")
  role <- c("selected","control","checked")
  key <- c(core,"split")
  check("support",key,continuous,tolerance=2e-9,relative=5e-10,labels=role)
  check("failures",key,character())
  check("decomposition",c("baseline","outcome","metric"),continuous)
  check("imbalance",c(key,"variable"),"difference",".tsv.gz")
  check("pairs",c(key,"id"),c("weight","selected_gap","held_gap"),".tsv.gz",1e-10,labels=role)
  check("weights",c(core,"block"),c("high","low"),".tsv.gz",1e-10)
  check("effects",c(core,terms),continuous)
  check("samples",c(core,terms,"key"),c("high_signal","low_signal","log_contrast"),".tsv.gz",labels="collection")
}
folder <- file.path(prior,"block_all")
prefix <- "within_contribution_all_"
k <- c("mode","driver","area","match","baseline","subset","zero","outcome")
check("summary",c(k,"metric"),continuous)
check("genes",c(k,"id"),c("contribution_within","contribution_amount","gene_fraction_pp"),".tsv.gz")
check("samples",c(k,"control","mutant"),c("total","within","amount","fixed_fraction","unweighted_fraction"),".tsv.gz")
if (length(traces)) {
  values <- rbindlist(traces,fill=TRUE)
  write_precise(values,file.path(proof,"29ps_extension_signs.tsv"))
  print(values[,.(n=.N,largest=max(abs(current-source))),by=.(module,field)])
  stopifnot(max(abs(values$current))<1e-10,max(abs(values$source))<1e-10)
} else cat("No fitted effect or interval sign difference.\n")
