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
out <- "29_position/tables"
replay <- Sys.getenv("BAP1_POSITION_REPLAY")
proof <- "verification/chromatin"
# The two independent overlap fits use the 29c17 bounds for
# probabilities and covariate residuals. Require the exact
# outer positions, labels, tie flags, support and directions.
# Library differences and chromosome intervals allow 2e-9
# absolute with a further 1e-10 relative for effective sizes.
for (stage in c("initial","all")) {
  prior <- if (stage=="initial") reference else file.path(replay,"all")
  prefix <- paste0("pair_shares_",stage,"_")
  tag <- paste0("29ps_pairs_",stage,"_")
  check <- function(name,keys,continuous,limit=2e-9,cuts=list(),labels=character()) {
    suffix <- if (name %in% c("effects","failed","frequencies")) ".tsv" else ".tsv.gz"
    file <- paste0(prefix,name,suffix)
    x <- new(file,chars=labels)
    y <- record(prior,file,chars=labels)
    compare_tables(paste0(tag,name),x,y,keys,continuous,limit,1e-10,thresholds=cuts)
  }
  check("support",c("setting","split"),
       c("mass_nearer","ess","max_weight","smd","mean_separation","assigned_gap","validation_gap","share_gap"),
       1e-8,list(ess=100,smd=1e-5,assigned_gap=0,validation_gap=0,share_gap=1e-7),c("selected","control","checked"))
  check("failed",c("setting","split"),character())
  names_here <- names(new(paste0(prefix,"positions.tsv.gz")))
  masses <- setdiff(names_here,c("split","gene","high","low","validated"))
  cuts <- c(masses,"validated")
  check("positions",c("split","gene"),cuts,1e-10,setNames(rep(list(0),length(cuts)),cuts))
  check("constraints",c("setting","marker","key"),"average",1e-8)
  check("library",c("setting","zero","outcome","sample"),c("share","validated","effective"))
  terms <- c("estimate","low","high","chr_low","chr_high","unpaired_low","unpaired_high")
  check("effects",c("setting","zero","comparison","outcome"),c(terms,"effective","validated","variance","df","first","second"),
        cuts=setNames(rep(list(0),length(terms)),terms))
  check("frequencies",c("marker","direction"),c("proportion","weighted","chr_low","chr_high"))
  file <- paste0(prefix,"genes.tsv.gz")
  changes <- setdiff(names(new(file)),c("id","name","chrom","weight"))
  x <- new(file)
  y <- record(prior,file)
  stopifnot(identical(x$id,y$id))
  crossings <- rbindlist(lapply(changes,function(nm) {
    same <- sign(x[[nm]])==sign(y[[nm]])
    i <- which(!same)
    if (!length(i)) return(NULL)
    data.table(id=x$id[i],name=x$name[i],field=nm,R=x[[nm]][i],source=y[[nm]][i])
  }))
  if (nrow(crossings)) {
    write_precise(crossings,file.path(proof,paste0("29ps_gene_signs_",stage,".tsv")))
    print(head(crossings))
  }
  # Keep every native zero crossing with an exact-count
  # witness. The separate historical solver path must recover
  # all earlier signs without exceptions.
  historical <- new("historical_gene_directions.tsv.gz")
  compare_tables(paste0(tag,"historical_genes"),historical,y,"id",c(changes,"weight"),2e-9,
          thresholds=setNames(rep(list(0),length(changes)),changes))
  if (nrow(crossings)) {
    witnesses <- new("collection_ties.tsv")
    witnesses[,field:=ifelse(collection=="overall",marker,paste0(marker,"_",collection))]
    join <- merge(crossings,witnesses,by=c("id","name","field"),suffixes=c("_observed","_proof"))
    stopifnot(nrow(join)==nrow(crossings),all(join$all_pairs_tied),all(join$corrected==0))
    print(join[,.(name,field,R,source_observed,corrected)])
  }
  compare_tables(paste0(tag,"native_genes"),x,y,"id",c(changes,"weight"),2e-9,
                 thresholds=setNames(rep(list(0),4L),c("early","adult","me1","ac")))
  flags <- new(paste0(prefix,"joint_flags.tsv.gz"))
  stopifnot(identical(flags$id,y$id))
  for (name in setdiff(names(flags),c("id","name"))) {
    criteria <- strsplit(name,"_",fixed=TRUE)[[1L]]
    keep <- rep(TRUE,nrow(y))
    for (j in 1:3) {
      value <- y[[c("adult","me1","ac")[j]]]
      keep <- keep & if (criteria[j]=="higher") value>0 else value<0
    }
    stopifnot(identical(keep,flags[[name]]))
  }
}

