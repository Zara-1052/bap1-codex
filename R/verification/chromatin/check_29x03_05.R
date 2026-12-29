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
source("29_ub_dependence/site_definitions.R")
replay <- Sys.getenv("BAP1_CROSS_REPLAY")
proof <- "verification/chromatin"
panels <- c(setdiff(names(labels),"flat"),"first",paste0("flat_",c("all",0:7)))
individual <- list()
traces <- list()
# Final probabilities and moments require 1e-9 absolute and
# 1e-10 relative for ESS. The earlier optimizer did not refine
# moment constraints. Its actual retained acceptance criterion
# is 1e-6 for the moments, with 1e-7 for the mass comparison.
# For its ESS and derived summaries use 1e-6 relative, backed
# by the original SciPy run below. All assignment and rejection
# counts and every membership must be identical in both versions.
for (panel_name in panels) {
  first <- panel_name=="first"
  flat <- startsWith(panel_name,"flat_")
  phase <- if (first) "first" else if (flat) "flat" else "refined"
  path <- file.path(replay,phase)
  name <- if (first) "primary" else panel_name
  key <- if (flat) c("fold","method","partition") else c("panel","method","definition","split")
  out <- if (first) file.path(exposure_root,"first") else exposure_root
  prior <- if (first) file.path(reference,"../earlier/cross_first") else reference
  prefix <- if (flat) paste0(name,"_") else paste0("cross_",name,"_")
  tag <- paste0("29x03_",panel_name)
  support_file <- paste0(prefix,"support.tsv")
  ids <- if (flat) c("assignment","verification","k36_assign","k36_baseline","k36_check") else
       c("source","control","held")
  fields <- names(record(prior,support_file))
  ids <- intersect(ids,fields)
  x <- new(support_file,chars=ids)
  y <- record(prior,support_file,chars=ids)
  z <- record(path,support_file,chars=ids)
  optimizer <- c("iterations","status","message","max_smd","bfgs_success","bfgs_status",
                 "bfgs_message","n_refine","final_gradient","max_weight_change")
  if (first) optimizer <- c(optimizer,"converged")
  fixed <- setdiff(names(y),optimizer)
  quantities <- intersect(fixed,c("p25","p75","lower","upper","ess0","ess1","ess2","ess3",
     "minimum_ess","maximum_weight","dual_value"))
  cuts <- intersect(fixed,c("p25","p75","lower","upper"))
  exact <- c(key,cuts)
  compare_tables(paste0(tag,"_cuts"),x[,..exact],y[,..exact],key,cuts,1e-12)
  compare_tables(paste0(tag,"_solver"),z,y,key,c(quantities,intersect(names(y),c("max_smd","final_gradient","max_weight_change"))),
                1e-10,1e-12)
  abs <- if (first) 1e-6 else 1e-9
  rel <- if (first) 1e-6 else 1e-10
  compare_tables(paste0(tag,"_fits"),x[,..fixed],y[,..fixed],key,quantities,abs,rel,
          thresholds=list(minimum_ess=10,maximum_weight=.35))
  stopifnot(all(x$max_smd<1e-6),all(y$max_smd<1e-6))
  native <- c(key,intersect(optimizer,names(y)))
  traces[[panel_name]] <- merge(x[,..native],y[,..native],by=key,suffixes=c("_R","_SciPy"))
  if (!first) {
    failure <- paste0(prefix,"unsupported.tsv")
    bad <- record(prior,failure)
    f <- new(failure)
    compare_tables(paste0(tag,"_unsupported"),f,bad,key,intersect(names(f),cuts),1e-12)
  }
  weights <- paste0(prefix,"weights.tsv.gz")
  input <- if (flat) c("assignment","verification") else character()
  fields <- if (flat) c("fold","method","landmark") else c("definition","method","landmark")
  mass_tol <- if (first) 1e-7 else 1e-9
  compare_tables(paste0(tag,"_weights"),new(weights,chars=input),record(prior,weights,chars=input),
        fields,c(four,if (flat)c("change","held_change")),mass_tol,thresholds=setNames(rep(list(0),4),four))
  for (file in c("means.tsv.gz","balance.tsv.gz",if (flat) "validation.tsv")) {
    keys <- if (file=="validation.tsv") c("method","fold","held_pair","group") else
        c(key,"variable",if (file=="balance.tsv.gz") c("left","right"))
    src <- record(prior,paste0(prefix,file),chars=input)
    quantities <- setdiff(names(src)[vapply(src,is.numeric,TRUE)],keys)
    compare_tables(paste0(tag,"_",sub("[.].*","",file)),new(paste0(prefix,file),chars=input),src,
        keys,quantities,abs,rel)
  }
  captured <- record(path,"weights.tsv")
  observed <- readRDS(file.path(out,paste0(prefix,"individual.rds")))
  observed[,match_id:=captured[observed,on=key,which=TRUE]]
  stopifnot(!anyNA(observed$match_id))
  check <- observed[,{
    i <- captured$index[match_id[1L]]
    stem <- file.path(path,as.character(i))
    pos <- readBin(paste0(stem,".position"),integer(),size=4L,n=.N+1L,endian="little")+1L
    expected <- readBin(paste0(stem,".group"),integer(),size=1L,n=.N+1L)
    stopifnot(length(pos)==.N,length(expected)==.N,all(pos==position),all(expected==group))
    fitted <- file.exists(paste0(stem,".weight"))
    stopifnot(all(is.finite(mass)==fitted))
    gap <- 0
    if (fitted) {
      old <- readBin(paste0(stem,".weight"),numeric(),size=8L,n=.N+1L,endian="little")
      gap <- max(base::abs(mass-old))
      stopifnot(length(old)==.N,all(mass>0),all(old>0),gap<mass_tol)
    }
    list(source_index=i,rows=.N,accepted=fitted,max_error=gap)
  },by=key]
  print(check[,.(sets=.N,n=sum(rows),largest=max(max_error),failed=sum(!accepted))])
  individual[[panel_name]] <- check
}
write_precise(rbindlist(individual,idcol="study",fill=TRUE),file.path(proof,"29x03_all_rotations.tsv"))
write_precise(rbindlist(traces,idcol="study",fill=TRUE),file.path(proof,"29x03_optimizer_comparison.tsv.gz"))
