# Rscript verification/core/file_calls.R
# Which calculations mention the same saved file?
# Inspect the R parser's call locations without running any study code.
# Inputs are all R scripts in the numbered chapters and shared directory.
# Outputs are the file calls, imports and consumer index in verification.
# Run from research/R. A link here is a prompt to read the indicated line.
# It does not establish which branch, option or release was used in a run.

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
roots <- list.dirs(".", recursive=FALSE, full.names=FALSE)
roots <- c(sort(roots[grepl("^[0-9][0-9]_",roots)]), "shared")
files <- sort(list.files(roots,pattern="[.]R$",recursive=TRUE,full.names=TRUE))
out <- "verification/core"
input_calls <- c("readRDS","load","read.delim","read.csv","read.table","fread",
    "readLines","read_tsv","read_csv","read_excel","read_xlsx","read_parquet",
    "read_json","readBin","scan","readDNAStringSet","read_h5","read_bigwig","read_npz")
graphics <- c("ggsave","pdf","png","svg","cairo_pdf","tiff","jpeg")
output_calls <- c("write_precise","saveRDS","write.table","write.csv","writeLines",
    "fwrite","write_tsv","write_csv","write_parquet","write_json","writeBin")
lookup <- c("source","sys.source",input_calls,output_calls,graphics)

# 1. Only use scalar strings, literal concatenation and simple path
# variables. Never evaluate a study expression or substitute a sample ID.
# Reject names reused anywhere as local parameters or reassigned later.
literal <- function(expr,bindings) {
  if (is.character(expr) && length(expr)==1L) return(expr)
  if (is.symbol(expr)) return(bindings[[as.character(expr)]])
  if (!is.call(expr) || !is.symbol(expr[[1]])) return(NULL)
  op <- as.character(expr[[1]])
  # Show the path from the declared default. Do not inspect the
  # running session, which can point at another input release.
  if (op=="Sys.getenv" && length(expr)==3L && is.character(expr[[2]]))
    return(literal(expr[[3]],bindings))
  if (!op %in% c("file.path","paste0") || length(expr)<2L || !is.null(names(expr))) return(NULL)
  parts <- lapply(as.list(expr)[-1L],literal,bindings=bindings)
  if (any(lengths(parts)!=1L)) return(NULL)
  paste(unlist(parts),collapse=if (op=="file.path") "/" else "")
}
# Include top-level literal declarations in imported helpers, such as
# gene_table_dir in 38_gene_contacts/sites.R. Paths hidden in loops,
# conditional expressions and variables with no default stay
# unresolved. A formal argument can shadow a top-level name.
declared <- new.env(parent=emptyenv())
helper_defaults <- function(file) {
  if (!file %in% files) return(list())
  if (!exists(file,declared,inherits=FALSE)) {
    declared[[file]] <- list()
    declared[[file]] <- bound_paths(parse(file=file,keep.source=FALSE))
  }
  declared[[file]]
}
bound_paths <- function(expressions,parsed=NULL) {
  bindings <- list()
  names_used <- parsed$text[parsed$token=="SYMBOL_FORMALS"]
  lhs <- vapply(expressions,function(e) {
    if (is.call(e) && (identical(e[[1]],as.name("<-")) || identical(e[[1]],as.name("="))) &&
        is.symbol(e[[2]])) as.character(e[[2]]) else ""
  },"")
  names_used <- c(names_used,lhs[duplicated(lhs)])
  for (i in seq_along(expressions)) {
    e <- expressions[[i]]
    if (is.call(e) && identical(e[[1]],as.name("source")) &&
        length(e)>1L && is.character(e[[2]])) {
      add <- helper_defaults(e[[2]])
      chosen <- setdiff(names(add),names_used)
      if(length(chosen)) bindings[chosen] <- add[chosen]
    }
    if (lhs[i]!="" && !lhs[i] %in% names_used) {
      bindings[[lhs[i]]] <- literal(e[[3]],bindings)
    }
  }
  bindings
}

# 2. Functions have different positional arguments. Take the named
# argument first. A pipe can supply the table to a one-argument writer.
# Keep computed expressions for readers to inspect even when unresolved.
file_argument <- function(call,op) {
  args <- as.list(call)[-1L]
  if (!length(args)) return(NULL)
  names_to_try <- if (op=="write_parquet") "sink" else
      if (op %in% c("ggsave",graphics)) c("filename","file") else
      if (op %in% c("readBin","writeBin","readLines","writeLines")) "con" else
      c("file","input","path","source")
  named <- intersect(names_to_try,names(args))
  if (length(named)) return(args[[named[1]]])
  plain <- if(is.null(names(args))) args else args[names(args)==""]
  index <- if(op %in% output_calls && length(plain)>=2L) 2L else 1L
  if (!length(plain) || identical(plain[[index]],quote(expr=))) return(NULL)
  plain[[index]]
}
direct_packages <- new.env(parent=emptyenv())
inspect_script <- function(script) {
  expr <- parse(file=script,keep.source=TRUE)
  parsed <- getParseData(expr)
  # List direct package references as well as helpers. A reference in
  # an optional branch alone does not imply it must be installed.
  package <- parsed$text[parsed$token=="SYMBOL_PACKAGE"]
  pkg_idx <- which(parsed$token=="SYMBOL_FUNCTION_CALL" &
                   parsed$text %in% c("library","require","requireNamespace"))
  for (i in pkg_idx) {
    id <- parsed$parent[match(parsed$parent[i],parsed$id)]
    action <- tryCatch(parse(text=getParseText(parsed,id),keep.source=FALSE)[[1]],error=function(e) NULL)
    if (!is.null(action) && length(action)>=2L &&
        (is.symbol(action[[2]]) || is.character(action[[2]]))) {
      package <- c(package,as.character(action[[2]]))
    }
  }
  direct_packages[[script]] <- sort(unique(package))
  idx <- which(parsed$token=="SYMBOL_FUNCTION_CALL" & parsed$text %in% lookup)
  if (!length(idx)) return(NULL)
  bindings <- bound_paths(expr,parsed)
  calls <- parsed$parent[match(parsed$parent[idx],parsed$id)]
  # In these two functions source() is a parameter or local function.
  # Check the call text to avoid skipping future real file imports.
  selector <- switch(script,
      "22_ubiquitin/composition_sensitivity.R"=c("source(area)","source(counts)"),
      "32_promoters/promoter_features.R"=paste0('source("',c("reg","strict","intergenic","prom"),'")'),
      character())
  keep <- rep(TRUE,length(idx))
  if (length(selector)) {
    local <- which(parsed$text[idx]=="source")
    keep[local] <- !vapply(calls[local],function(k) getParseText(parsed,k) %in% selector,TRUE)
    stopifnot(sum(!keep)==length(selector))
  }
  idx <- idx[keep]
  calls <- calls[keep]
  if (!length(idx)) return(NULL)
  operation <- parsed$text[idx]
  line <- parsed$line1[idx]
  path <- argument <- character(length(idx))
  for (i in seq_along(idx)) {
    text <- getParseText(parsed,calls[i])
    item <- tryCatch(parse(text=text,keep.source=FALSE)[[1]],error=function(e) NULL)
    if(is.null(item)) next
    arg <- file_argument(item,operation[i])
    if(is.null(arg)) next
    argument[i] <- paste(deparse(arg,width.cutoff=300L),collapse=" ")
    value <- literal(arg,bindings)
    if(!is.null(value) && grepl("^([0-9]{2}_|shared/)",value) &&
       !grepl("[\t\r\n]",value)) path[i] <- value
  }
  role <- ifelse(operation %in% c("source","sys.source"),"import",
        ifelse(operation %in% input_calls,"read","write"))
  data.table(script,line,role,operation,path,argument)
}
found <- vector("list",length(files))
for (i in seq_along(files)) {
  if (i%%500L==0L) cat(i,"files reached",files[i],"\n")
  found[[i]] <- tryCatch(inspect_script(files[i]),error=function(e) stop(files[i]," ",e$message))
}
packages <- data.table(script=files,declared=vapply(files,function(s)paste(direct_packages[[s]],collapse=", "), ""))
fwrite(packages,file.path(out,"package_references.tsv"),sep="\t")
records <- rbindlist(found)
records[, available:=ifelse(nzchar(path),file.exists(path),NA)]
fwrite(records,file.path(out,"file_calls.tsv.gz"),sep="\t",quote=TRUE)
imports <- records[role=="import",.(script,line,path,available)]
fwrite(imports,file.path(out,"imports.tsv"),sep="\t")
indirect <- imports[is.na(available) | !available]
print(indirect)
if (nrow(indirect)) stop("Check every unresolved import")
print(records[,.(calls=.N,local=sum(nzchar(path)),present=sum(available,na.rm=TRUE)),by=role])

# 3. Report a direct path match only when the file exists. Several
# sections can write the same name. Show each candidate rather than
# inferring an execution order or propagating a change automatically.
inputs <- records[role=="read" & available==TRUE,.(path,reader=script,read_line=line)]
outputs <- records[role=="write" & available==TRUE,.(path,writer=script,write_line=line)]
outputs[,writers:=uniqueN(writer),by=path]
edges <- merge(unique(outputs),unique(inputs),by="path",allow.cartesian=TRUE)
edges <- edges[reader!=writer]
setorder(edges,writer,write_line,reader,read_line)
fwrite(edges[,.(writer,write_line,path,reader,read_line,writers)],"verification/consumers.tsv",sep="\t")
cat("Direct path joins",nrow(edges),"on",uniqueN(edges$path),"different files.",
    uniqueN(edges$reader),"distinct readers and",uniqueN(edges$writer),"writers\n")
