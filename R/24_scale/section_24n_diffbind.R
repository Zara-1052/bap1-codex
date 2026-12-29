# 24_scale/section_24n_diffbind.R
# What can retained DiffBind outputs tell us about the scale and direction?
# Unit: one tested adult H2AK119ub interval in each laboratory release.
# Inputs: original DPA tables and the locally installed DiffBind 3.16.0.
# Outputs: tables/diffbind/ defaults and every row's call and sign agreement.
# Working directory: research/R
# Rscript 24_scale/section_24n_diffbind.R
# On EC2 use /home/ubuntu/miniconda3/envs/diffbind/bin/Rscript.

suppressPackageStartupMessages(library(DiffBind))
dpa <- "/data2/rs_256/workdir/DPA"
out <- "24_scale/tables/diffbind"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
folders <- c("original","fin_forfigures","fin_forfigures","in_K27me3","in_K27me3")
studies <- c("H2AK119ub_adult_BAP1","H2AK119ub_adult_BAP1_v2","H2AK119ub_adult_BAP1_v3",
             "H2AK119ub_K27me3only","H2AK119ub_v3_BAP1_K27me3")
paths <- file.path(dpa,folders,studies,paste0(studies,"_diffbind_results.txt"))
q <- .05

# 24n.1  Read the installed package defaults ----
# Version and sample sheet were inferred from the archived environment.
# The package example reveals defaults. It does not establish the settings
# of a particular laboratory user or whether blacklisting succeeded.
data(tamoxifen_peaks)
version <- as.character(packageVersion("DiffBind"))
cat("DiffBind",version,"\n")
config <- tamoxifen$config[c("AnalysisMethod","doBlacklist","doGreylist","bUsePval","th")]
constants <- c(DESeq2=DBA_DESEQ2,edgeR=DBA_EDGER,default=DBA_NORM_DEFAULT,
               library=DBA_NORM_LIB,lib_default=DBA_LIBSIZE_DEFAULT,full=DBA_LIBSIZE_FULL)
settings <- list(config=config,constants=constants,normalize=formals(dba.normalize),
                 analysis=formals(dba.analyze)[c("method","bBlacklist","bGreylist","bReduceObjects")],
                 count=formals(dba.count)[c("summits","filter","bRemoveDuplicates","minCount",
                                             "score","bScaleControl","bSubControl")])
print(settings)
saveRDS(settings,file.path(out,"defaults.rds"))
normalization <- deparse(DiffBind:::pv.normalize)
where <- grep("normalize == PV_NORM_DEFAULT",normalization,fixed=TRUE)
cat(head(grep("LIBSIZE|default|DEFAULT|NORM_LIB|RLE|TMM",normalization,value=TRUE),60),sep="\n")
if (length(where))
  cat(normalization[max(1L,where[1]-30L):min(length(normalization),where[1]+30L)],sep="\n")
cat(grep("summits",deparse(dba.count),value=TRUE),sep="\n")
cat(head(grep("summits",deparse(DiffBind:::pv.counts),value=TRUE),30),sep="\n")

# 24n.2  Test call direction in each retained report separately ----
# Three files lack a header. Use their 401 bp closed coordinates and
# the column order recorded in the two named reports. Concentration
# difference and fitted Fold are separate quantities.
names_expected <- c("seqnames","start","end","width","strand","Conc",
                    "Conc_mut","Conc_ctrl","Fold","p.value","FDR")
measurements <- list()
summary <- list()
for (i in seq_along(paths)) {
  named <- startsWith(readLines(paths[i],n=1L),"seqnames")
  d <- read.delim(paths[i],header=named,check.names=FALSE)
  if (!named) names(d) <- names_expected
  stopifnot(identical(names(d),names_expected),all(d$end-d$start+1L==d$width))
  d$call <- ifelse(d$FDR<q & d$Fold>0,"up",ifelse(d$FDR<q & d$Fold<0,"down","none"))
  d$difference <- d$Conc_mut-d$Conc_ctrl
  d$sign_agrees <- sign(d$Fold)==sign(d$difference)
  measurements[[studies[i]]] <- d
  summary[[i]] <- data.frame(study=studies[i],path=paths[i],rows=nrow(d),
      width_min=min(d$width),width_max=max(d$width),up=sum(d$call=="up"),down=sum(d$call=="down"),
      median_fold=median(d$Fold),median_concentration_difference=median(d$difference),
      negative=mean(d$difference<0),sign_agreement=mean(d$sign_agrees))
}
tab <- do.call(rbind,summary)
print(tab[,setdiff(names(tab),"path")])
saveRDS(measurements,file.path(out,"calls.rds"))
for (field in names(tab)[vapply(tab,is.double,TRUE)]) tab[[field]] <- sprintf("%.17g",tab[[field]])
write.table(tab,file.path(out,"releases.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
cat("Saved defaults, sign checks and release summaries in",out,"\n")
