# Rscript verification/contacts/check_92r6.R
# Static source inspection and original scope checks. Recompute the path
# globs from the reviewed launch script without running that script.
source("verification/contacts/compare.R")
p <- "92_provenance/tables/read_scope"
v <- "verification/contacts"
m <- "../reviews/opus_audit/coverage_matrix"
one <- readLines(file.path(m,"logs/scope_checks.log"))
two <- readLines(file.path(m,"logs/scope_checks_2.log"))
three <- readLines(file.path(m,"verify/logs/w3_paths.log"))
read <- function(name) fread(file.path(p,paste0(name,".tsv")))
checks <- list()
file <- strsplit(grep("^FILE\t",one,value=TRUE),"\t")
expected <- rbindlist(lapply(file,function(x) data.table(label=x[2],path=x[3],sha16=sub("sha16=","",x[4]))))
checks$files <- check_columns(read("lab_scripts")[,sha16:=substr(sha256,1L,16L)],expected,
                             "laboratory source hashes",keys="label")
matches <- grep("^  [[:alnum:]_.]+:[0-9]+: ",one,value=TRUE)
expected <- data.table(label=sub(":.*","",trimws(matches)),
              line=as.integer(sub("^  [^:]+:([0-9]+): .*","\\1",matches)),
              setting=sub("^  [^:]+:[0-9]+: ","",matches))
# Embedded quotes in R's TSV representation must be decoded before
# comparing selected commands to the raw text log.
commands <- as.data.table(read.delim(file.path(p,"pipeline_lines.tsv"),quote='"',
              check.names=FALSE,stringsAsFactors=FALSE))
checks$options <- check_columns(commands,expected,"pipeline settings",keys=c("label","line"))
expected <- strsplit(grep("^KSEQ\t",two,value=TRUE),"\t")
expected <- rbindlist(lapply(expected,function(x) data.table(line=as.integer(x[2]),setting=paste(x[-(1:2)],collapse="\t"))))
checks$cut <- check_columns(read("trimming_lines"),expected,"kseq settings",keys="line")
checks$rule <- check_columns(read("trim_rule")[input!=output],data.table(setting=42,input=42,output=36),
                            "only predicted cut")
# The shell source has three fixed path prefixes. Only expand those
# prefixes and space-separated patterns on its explicit chk lines.
D <- "/data2/rs_256/workdir/DPA"
V <- "/data2/codex/repos/mariner_hi-c/biomodal/downstream/scripts/viz_sections"
R <- normalizePath("..")
calls <- grep("^chk W3-",readLines(file.path(m,"verify/w3_paths.sh")),value=TRUE)
paths <- rbindlist(lapply(calls,function(line) {
    id <- strsplit(line," ")[[1]][2]
    clean <- sub('^chk [^ ]+ "(.*)"$',"\\1",line)
    clean <- gsub("$R",R,gsub("$V",V,gsub("$D",D,clean,fixed=TRUE),fixed=TRUE),fixed=TRUE)
    globs <- strsplit(clean," ",fixed=TRUE)[[1L]]
    data.table(check=id,pattern=globs,files=lengths(lapply(globs,Sys.glob)))
}))
write_precise(paths,file.path(v,"92r6_paths.tsv"))
expected <- strsplit(grep("^PATH",three,value=TRUE),"\t")
b <- rbindlist(lapply(expected,function(x) data.table(check=x[2],pattern=x[3],matches=as.integer(sub("matches=","",x[4])))))
a <- paths[,.(pattern=paste(pattern,collapse=" "),matches=sum(files)),by=check]
# METHODS_AUDIT_2026-12-19.md is no longer present at the reported
# path. Retain that disagreement and require all other counts to match.
matched <- merge(a,b,by="check",suffixes=c("_now","_then"),all=TRUE)
matched[,difference:=matches_now-matches_then]
write_precise(matched,file.path(v,"92r6_path_changes.tsv"))
print(matched[difference!=0])
checks$path_names <- check_columns(a,b,"wave-three path patterns",keys="check",fields="pattern")
checks$paths <- check_columns(a[check!="W3-15"],b[check!="W3-15"],"other path counts",keys="check")
stopifnot(matched[check=="W3-15",difference]== -1L,
          identical(paths[files==0,pattern],"/data2/rs_256/hic/cool/paper/METHODS_AUDIT_2026-12-19.md"))
analyze <- file.path(D,c("ap_ml_diffbind.R","ap_ml_diffbind_peaklist.R"))
found <- unlist(lapply(analyze,function(file) {
    x <- readLines(file,warn=FALSE)
    i <- grep("annotatePeak|ChIPseeker|select=",x)
    if (length(i)) paste(file,i,x[i],sep=":")
}))
stopifnot(identical(head(found,10),grep("^/data2/.*[.]R:",three,value=TRUE)))
stopifnot(setequal(list.files(file.path(D,"in_K27ac")),grep("^[A-Z][A-Za-z0-9]+_inK27ac_",three,value=TRUE)))
write_comparisons(checks,"92r6.tsv")
