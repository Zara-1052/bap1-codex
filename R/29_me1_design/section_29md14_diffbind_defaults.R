# 29_me1_design/section_29md14_diffbind_defaults.R
# Which selection and transformation does the installed candidate version of DiffBind use?
# Unit    an installed function signature, transformation statement or named constant
# Inputs  joint_state DiffBind and 29c01 candidate laboratory script paths
# Outputs 29_me1_design/tables/ version, matched statement hashes, function signatures and plotting settings
# From research/R in joint_state run
# Rscript 29_me1_design/section_29md14_diffbind_defaults.R

suppressPackageStartupMessages(library(DiffBind))
library(data.table)
setDTthreads(1L)
out <- "29_me1_design/tables"
ns <- asNamespace("DiffBind")
all_names <- ls(ns,all.names=TRUE)
public <- c("dba.plotPCA","dba.report","dba.analyze","dba.contrast","dba.count","dba.normalize")
queries <- c("pv.getPlotData","pv.pcmask","pv.plotPCA","dba.plotHeatmap","pv.DBAreport","dba.plotMA",
             "pv.plotMA","dba.normalize","dba.count")
constants <- c("DBA_DESEQ2","DBA_EDGER","DBA_NORM_DEFAULT","DBA_LIBSIZE_FULL","DBA_SCORE_NORMALIZED")
hash <- function(text) digest::digest(paste(text,collapse="\n"),serialize=FALSE,algo="sha256")
print(sessionInfo())

# 29md14.1  Inspect defaults in this installation before interpreting a historical display ----
# A current package signature cannot establish the invocation
# of the original program. Keep both candidate scripts separate.
sources <- fread("29_coding/tables/h3k27me1_sources.tsv")
folder <- dirname(sources[label=="script_candidate",path])
paths <- file.path(folder,c("diffbind_peaklist_summits_false.R","ap_ml_diffbind_peaklist_summits_false.R"))
patterns <- c("PCA","pca","config","Config","Count","consensus","DESeq","deseq","dba.norm","Normalize")
related <- grep(paste(patterns,collapse="|"),all_names,value=TRUE)
print(related)
software <- data.table(package="DiffBind",version=as.character(packageVersion("DiffBind")),path=find.package("DiffBind"))
fwrite(software,file.path(out,"diffbind_version.tsv"),sep="\t")
parameters <- rbindlist(lapply(unique(c(public,queries)),function(name) {
  if (!name %in% all_names) return(data.table(name,available=FALSE))
  fn <- get(name,ns)
  args <- formals(fn)
  data.table(name,available=TRUE,argument=names(args),value=vapply(as.list(args),
             function(value)paste(deparse(value),collapse=" "),""))
}),fill=TRUE)
values <- rbindlist(lapply(constants,function(name)
   data.table(name,value=if (name %in% all_names) as.character(get(name,ns)) else NA_character_)))
print(parameters[name=="dba.plotPCA"])
print(values)
fwrite(parameters,file.path(out,"diffbind_signatures.tsv"),sep="\t")
fwrite(values,file.path(out,"diffbind_constants.tsv"),sep="\t")
fwrite(data.table(name=related),file.path(out,"diffbind_related.tsv"),sep="\t")

# 29md14.2  Inspect threshold, feature mask, count transformation and scoring ----
# Retain line numbers and hashes so the exact implementation can
# be checked against this installation. Display relevant lines of
# evidence interactively, without embedding the entire package.
catalog <- list()
inspect <- function(name,width,pattern,scope,neighbors=FALSE) {
  fn <- get(name,ns)
  if (!is.function(fn)) return(NULL)
  text <- deparse(body(fn),width.cutoff=width)
  selected <- grep(pattern,text,perl=TRUE)
  if (neighbors) selected <- sort(unique(c(selected-1L,selected,selected+1L)))
  if (scope=="selected" && name %in% c("pv.getPlotData","pv.pcmask")) selected <- seq_along(text)
  selected <- selected[selected>0L & selected<=length(text)]
  if (!length(selected)) return(NULL)
  if (name %in% c("pv.getPlotData","pv.pcmask","pv.plotPCA","dba","dba.plotPCA","pv.DBAreport"))
    print(text[intersect(selected,grep("prcomp|log2|\\$th |bLog",text))])
  data.table(scope,name,line=selected,width,sha256=vapply(text[selected],hash,""))
}
candidates <- grep("^pv.*[Pp][Cc][Aa]|[Cc]onfig|^dba$|^dba[.](report|count|analyze|contrast|normalize)$",
              all_names,value=TRUE)
first <- "config.*th|0[.]05|report|dba[.]count|DBA_DESEQ|DBA_NORM|DBA_LIBSIZE|contrast|thresh|bUsePval|princomp|prcomp|scale[(]"
second <- "th[ ]*(<-|=)[ ]*0[.]05|th[ ]*(<-|=)[ ]*DBA|config[$]th[ ]*(<-|=)|pca[ ]*<-[ ]*prcomp|PC[ ]*<-[ ]*prcomp|scaled[ ]*=|prcomp[(]"
third <- paste("log2|log10|\\bth\\b|bUsePval|bLog|bPCA|normalize|Log2|Fold|prcomp|pv[.]pc|DBA_NORM|DBA_LIB|score|",
           "dba[.]report|pv[.]DBAreport|[cC]oncentr|[bB]inding|princomp|bNormalized|design|bBlacklist|mapQC|bUseSummarize",sep="")
fourth <- "log2[(].*[Cc]onc|[Cc]onc.*<-[ ]*log2|[cC]oncentration.*log|log2[(].*[mM]ean|log2[(].*[Cc]ounts|DBA_LIBSIZE_FULL.*rep|norm.*DBA_LIBSIZE_FULL"
catalog$setup <- rbindlist(lapply(candidates,inspect,135L,first,"setup"))
catalog$threshold <- rbindlist(lapply(ls(ns),inspect,145L,second,"threshold"))
catalog$selected <- rbindlist(lapply(intersect(queries,all_names),inspect,155L,third,"selected",TRUE))
catalog$expression <- rbindlist(lapply(ls(ns),inspect,160L,fourth,"expression"))
z <- rbindlist(catalog)
print(z[,.N,by=scope])
fwrite(z,file.path(out,"diffbind_statements.tsv"),sep="\t")
scripts <- rbindlist(lapply(paths,function(path) {
  x <- readLines(path,warn=FALSE)
  j <- grep("dba[.]|DBA_|pca|PCA",x)
  data.table(file=basename(path),line=j,code=x[j])
}))
fwrite(scripts,file.path(out,"diffbind_candidate_calls.tsv"),sep="\t")
cat("Saved candidate software settings and statement receipts in",out,"\n")
