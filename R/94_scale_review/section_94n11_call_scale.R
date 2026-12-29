# 94_scale_review/section_94n11_call_scale.R
# Did the analysis that generated differential calls use the plotting scale?
# Unit    One stored lab program or one package default affecting normalization.
# Inputs  DiffBind 3.16.0 and its local vignette, two laboratory script directories.
# Outputs 94_scale_review/tables/{call_defaults.rds,default_resolution.tsv,
#         package_rules.tsv,lab_programs.tsv,lab_calls.tsv,vignette_lines.tsv}.
# From research/R on EC2 in the diffbind environment run
# Rscript 94_scale_review/section_94n11_call_scale.R

suppressPackageStartupMessages(library(DiffBind))
source("94_scale_review/scale_inputs.R")
package <- system.file(package="DiffBind")
sources <- c(lab=file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/DPA"),
         repository=file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),
                              "mariner_hi-c/lab/pipeline-scripts/DPA"))
version <- as.character(packageVersion("DiffBind"))
variables <- c("method","normalize","library","background","spikein","offsets")

# 1. Start with user-visible defaults. The default method comes
# from the configuration. Read the package body that resolves these
# names before attributing a scale to a call.
n <- formals(dba.normalize)[variables]
d <- formals(dba)$config
constants <- c(default=DBA_NORM_DEFAULT,library=DBA_NORM_LIB,
        size_default=DBA_LIBSIZE_DEFAULT,full=DBA_LIBSIZE_FULL,
        DESeq2=DBA_DESEQ2,edgeR=DBA_EDGER)
print(n)
print(d)
print(constants)
code <- deparse(DiffBind:::pv.normalize)
hits <- grep("DBA_NORM_DEFAULT|NORM_LIB|LIBSIZE_FULL|default",code)
lines <- sort(unique(c(hits,130:200)))
rules <- data.frame(line=lines,code=code[lines])
print(rules[rules$line %in% c(149:155,189:192),],row.names=FALSE)
save_scale(rules,"package_rules.tsv")
saveRDS(list(version=version,normalize=n,config=d,constants=constants,
       hits=hits,code=code[lines]),file.path(tables,"call_defaults.rds"))

# 2. Trace the four branches named in the package. For a DESeq2
# analysis on full libraries the default is library-size normalization.
# Native RLE and TMM have additional read-normalization choices.
stopifnot(version=="3.16.0",grepl("DBA_DESEQ2",paste(deparse(d),collapse=" ")),
          identical(n$background,FALSE),identical(n$spikein,FALSE),
          identical(n$offsets,FALSE),grepl("PV_NORM_LIB",code[155]),
          grepl("pv$class[PV_READS, ]",code[192],fixed=TRUE))
choices <- data.frame(method=c(DBA_DESEQ2,DBA_DESEQ2,DBA_EDGER,DBA_DESEQ2,DBA_EDGER),
       request=c("default","default","default","native","native"),
       library=c("full","reads_in_peaks","full","full","full"))
choices$resolved <- with(choices,ifelse(method==DBA_EDGER,"TMM",
             ifelse(request=="native" | library=="reads_in_peaks","RLE","library size")))
print(choices)
save_scale(choices,"default_resolution.tsv")
vignette <- readLines(file.path(package,"doc/DiffBind.Rnw"),warn=FALSE)
statements <- grep("full library sizes|15,000bp|between 100bp and 600bp|to expect balanced changes|Any differences seen",vignette)
evidence <- data.frame(line=statements,text=vignette[statements])
print(evidence)
save_scale(evidence,"vignette_lines.tsv")

# 3. Never execute a lab processing script while inspecting it.
# Keep both the call sites and each file with no normalization call.
# One repository edgeR variant makes the unrestricted 'never' claim
# false. A script being present does not prove a specific past run.
files <- do.call(rbind,lapply(names(sources),function(id) {
  path <- list.files(sources[[id]],pattern="diffbind.*[.]R$",full.names=TRUE)
  data.frame(root=id,path)
}))
observed <- inventory <- list()
for (k in seq_len(nrow(files))) {
  path <- files$path[k]
  code <- readLines(path,warn=FALSE)
  useful <- !grepl("^[[:space:]]*#",code)
  normalization <- grep("dba.normalize(",code,fixed=TRUE)
  analysis <- grep("dba.analyze(",code,fixed=TRUE)
  chosen <- sort(unique(c(analysis,normalization,grep("spikein|method[[:space:]]*=[[:space:]]*DBA_DESEQ2",code))))
  observed[[k]] <- data.frame(path,line=chosen,text=code[chosen],active=useful[chosen])
  inventory[[k]] <- data.frame(files[k,],sha256=digest::digest(path,algo="sha256",file=TRUE),
       analysis=sum(useful[analysis]),normalization=sum(useful[normalization]),
       explicit_edgeR=any(grepl("DBA_EDGER",code[analysis])))
}
catalog <- do.call(rbind,inventory)
print(catalog[c("root","analysis","normalization","explicit_edgeR")])
print(subset(catalog,normalization>0))
save_scale(catalog,"lab_programs.tsv")
save_scale(do.call(rbind,observed),"lab_calls.tsv")
cat("Saved the installed defaults and",nrow(catalog),"stored program records in",tables,"\n")
print(sessionInfo())
