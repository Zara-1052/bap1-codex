# 65_gst_young/section_65gy20_saved_objects.R
# Which counts, normalizations and contrasts underlie the two early laboratory reports?
# Unit    A saved, full-width P12 or P13 DiffBind testing row and its source library.
# Inputs  Original P12 and P13 fitted objects and 65ga02 measured depth.
# Outputs 65_gst_young/tables/ object_libraries.tsv, object_settings.tsv,
#         package_defaults.tsv, package_fit_lines.tsv and object_{p12,p13}.rds.
# From research/R on EC2 in R_env run
# Rscript 65_gst_young/section_65gy20_saved_objects.R

suppressPackageStartupMessages({library(DiffBind);library(DESeq2)})
source("65_gst_runs/input_tables.R")
locations <- c(p12=file.path(dpa,releases["p12"],"diffbind_object.rds"),
               p13=file.path(dpa,releases["p13"],"diffbind_meCP2_object.rds"))
lib <- read_gst("library_size.tsv")
cat("DiffBind",as.character(packageVersion("DiffBind")),"DESeq2",as.character(packageVersion("DESeq2")),"\n")

# 1. Defaults can change. Keep the actual argument values and the
# relevant package code alongside the settings stored in each object.
procedures <- list(dba.normalize=c("normalize","library","background","method"),
   dba.count=c("summits","bRemoveDuplicates","minOverlap","score","mapQCth","bUseSummarizeOverlaps"),
   dba.analyze=c("method","bBlacklist","bGreylist"))
ns <- asNamespace("DiffBind")
defaults <- do.call(rbind,lapply(names(procedures),function(name) {
  args <- formals(get(name,envir=ns))[procedures[[name]]]
  data.frame(procedure=name,argument=names(args),
        setting=vapply(args,function(x) paste(deparse(x),collapse=" "),""),row.names=NULL)
}))
print(defaults)
write_precise(defaults,file.path(young_tables,"package_defaults.tsv"))
routines <- c("pv.normalize","pv.getCountsLowMem","pv.DEinitDESeq2","pv.DESeq2","pv.DESeq2ContrastResults","pv.allDESeq2")
evidence <- lapply(routines,function(name) {
  text <- deparse(get(name,envir=ns))
  terms <- "libsize|sizeFactors|estimateDispersions|nbinomWaldTest|fitType|lfcShrink|ashr|apeglm|results[(]|normalize|mapQCth|countBam"
  found <- grep(terms,text,ignore.case=TRUE)
  keep <- sort(unique(unlist(lapply(found,function(i) seq.int(max(1,i-1),min(length(text),i+2))))))
  if (!length(keep)) return(NULL)
  data.frame(routine=name,line=keep,code=text[keep])
})
write_precise(do.call(rbind,evidence),file.path(young_tables,"package_fit_lines.tsv"))

# 2. The reported peak positions and the analyzer's count matrix
# have the same row order inside a fitted object. Preserve every
# chromosome here, including contigs outside the autosomal exercise.
libraries <- settings <- list()
for (stage in names(locations)) {
  object <- readRDS(locations[[stage]])
  print(object)
  ids <- as.character(object$class["ID",])
  group <- as.character(object$class["Condition",])
  observed <- as.numeric(object$class["Reads",])
  stage_id <- toupper(stage)
  within_stage <- lib$stage==stage_id
  labels <- paste0(lib$stage,lib$genotype,lib$replicate)
  i <- match(ids,labels)
  stopifnot(!anyNA(i),all(within_stage[i]),!anyDuplicated(i),identical(group,lib$genotype[i]))
  meta <- data.frame(row.names=ids,Condition=factor(group,levels=c("ctrl","mut")))
  normalized <- object$norm$DESeq2
  design <- object$design
  contrast <- object$contrasts[[1]]
  libraries[[stage]] <- data.frame(stage,id=ids,track=lib$track[i],group,observed,
     measured=lib$diffbind_libsize[i],depth=normalized$lib.sizes,factor=normalized$norm.facs)
  print(libraries[[stage]])
  ranges <- as.data.frame(object$peaks[[1]])[key]
  raw <- do.call(cbind,lapply(object$peaks[seq_along(ids)],function(x) {
    if (!identical(peak_key(x),peak_key(ranges))) stop("Position mismatch in ",stage)
    x$Reads
  }))
  colnames(raw) <- ids
  storage.mode(raw) <- "integer"
  print(cbind(head(ranges,3),head(raw,3)))
  stopifnot(!anyDuplicated(ranges),all(raw>=0))
  report <- as.data.frame(dba.report(object,th=1))
  settings[[stage]] <- data.frame(stage,path=locations[[stage]],method=object$config$AnalysisMethod,
      mapq=object$config$mapQCth,blacklist=object$config$doBlacklist,greylist=object$config$doGreylist,
      summits=object$summits,minOverlap=object$minOverlap,design=as.character(design),
      first=contrast$name1,second=contrast$name2,type=contrast$contrastType,
      library_method=normalized$lib.method,normalization=normalized$norm.method,
      filter_value=normalized$filter.val,n=nrow(report),min_fdr=min(report$FDR),
      calls=sum(report$FDR<.05),calls_10=sum(report$FDR<.1))
  print(settings[[stage]])
  saveRDS(list(interval=ranges,raw=raw,metadata=meta,depth=observed,normalization=normalized$norm.facs,
      model_counts=DESeq2::counts(object$DESeq2$DEdata),contrast=contrast$contrast,report=report),
      file.path(young_tables,paste0("object_",stage,".rds")))
  rm(object,contrast,report)
  invisible(gc())
}
write_precise(do.call(rbind,libraries),file.path(young_tables,"object_libraries.tsv"))
write_precise(do.call(rbind,settings),file.path(young_tables,"object_settings.tsv"))
cat("Saved both DiffBind measurement sets and settings in",young_tables,"\n")
print(sessionInfo())
