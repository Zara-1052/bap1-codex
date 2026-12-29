# 64_atac/section_64t_changed_calls.R
# Which ATAC discoveries depend on a single base or the mean size convention?
# Unit    A matched pair of models of the same peak set, design and alignment records.
# Inputs  Both size conventions in 64h, 64h2, 64i, 64r3 and both coordinates in 64l–m.
# Outputs 64_atac/changes/{comparisons.tsv,changed_rows.tsv.gz,quantization.tsv,
#         rounded_crossings.tsv.gz,heldout.tsv} with the affected keys and estimates.
# From research/R run   Rscript 64_atac/section_64t_changed_calls.R

source("shared/precision.R")
root <- "64_atac"
new <- file.path(root,"arithmetic")
out <- file.path(root,"changes")
dir.create(out,showWarnings=FALSE)
data.table::setDTthreads(1L)
full <- read.delim(file.path(root,"tables/universe_fullpeak_autosomal.tsv.gz"))
summit <- read.delim(file.path(root,"tables/universe_summit_autosomal.tsv.gz"))
all_full <- readRDS(file.path(root,"tables/reports.rds"))$full
stopifnot(!anyDuplicated(full$rid),!anyDuplicated(summit$rid))
keys <- function(fit) {
  # The original per-date and extra fits lacked row names. Those
  # retain the full autosomal matrix order checked in 64h2 and 64i.
  if (is.null(fit$rows)) {
    stopifnot(nrow(fit$values)==nrow(full))
    full$rid
  } else as.integer(sub("^r","",fit$rows))
}
effects <- function(fit) {
  d <- fit$values
  if (fit$engine=="edgeR") {
    x <- data.frame(rid=keys(fit),lfc=d$logFC,se=NA_real_,p=d$PValue,q=d$FDR)
  } else {
    x <- data.frame(rid=keys(fit),lfc=d$log2FoldChange,se=d$lfcSE,p=d$pvalue,q=d$padj)
  }
  x$call <- !is.na(x$q) & x$q<.05
  x
}

# 1. Assess the size divisor while holding every raw count constant.
# The size-factor ratios are unchanged, but DESeq2 re-estimates the
# local dispersion trend and independent filtering. Compare each ID
# and uncertainty, then record every gain or loss of membership.
compare_calls <- function(original,updated,model,choice,family) {
  first <- readRDS(file.path(original,paste0(model,".rds")))
  second <- readRDS(file.path(updated,paste0(model,".rds")))
  a <- effects(first)
  b <- effects(second)
  stopifnot(identical(a$rid,b$rid),identical(first$engine,second$engine),
            identical(first$design,second$design))
  if (choice=="divisor") {
    relative <- first$factors/second$factors
    stopifnot(max(abs(relative/relative[1L]-1))<1e-12)
  }
  shift <- b$lfc-a$lfc
  se <- b$se-a$se
  d <- abs(second$dispersion-first$dispersion)
  both <- a$call & b$call
  opposite <- both & sign(a$lfc)!=sign(b$lfc)
  missing <- xor(is.na(a$q),is.na(b$q)) | xor(is.na(a$lfc),is.na(b$lfc))
  changed <- which(a$call!=b$call | opposite | missing)
  row <- data.frame(choice,family,model,engine=first$engine,regions=nrow(a),
    before=sum(a$call),after=sum(b$call),added=sum(!a$call & b$call),
    lost=sum(a$call & !b$call),opposite=sum(opposite),missing_changed=sum(missing),
    before_share=mean(a$lfc[a$call]>0),after_share=mean(b$lfc[b$call]>0),
    median_delta=median(shift,na.rm=TRUE),max_absolute_delta=max(abs(shift),na.rm=TRUE),
    max_se_delta=if (all(is.na(se))) NA_real_ else max(abs(se),na.rm=TRUE),
    max_dispersion_delta=max(d,na.rm=TRUE),
    max_q_delta=max(abs(b$q-a$q),na.rm=TRUE))
  detail <- data.frame(choice=rep(choice,length(changed)),family=rep(family,length(changed)),
    model=rep(model,length(changed)),rid=a$rid[changed],call=a$call[changed],
    updated_call=b$call[changed],lfc=a$lfc[changed],updated_lfc=b$lfc[changed],
    se=a$se[changed],updated_se=b$se[changed],q=a$q[changed],updated_q=b$q[changed])
  list(summary=row,crossings=detail)
}
first <- compare_calls(file.path(root,"models/fullpeak"),file.path(new,"models/fullpeak"),
                       "diffbind_full_library","divisor","fullpeak")
print(first$summary)
print(head(first$crossings))

# 2. Compare normalization and coordinate changes separately. The
# one-base correction applies to the full BED peaks, not the summit
# workbook. The independent read/pair branch already used arithmetic
# size factors in DESeq2 and has a distinct edgeR analysis.
families <- c(fullpeak="models/fullpeak",summit="models/summit",bed_full="models/bed_full",
              by_date="replication",by_date_bed="replication_bed",
              omission="mutant_one/fullpeak",omission_bed="mutant_one/bed_full")
pairs <- data.frame(family=names(families),change="divisor",
                   before=file.path(root,families),after=file.path(new,families))
for (folder in c(root,new)) {
  labels <- if (folder==root) c("geometric","geometric_date","geometric_omission") else
                              c("arithmetic","arithmetic_date","arithmetic_omission")
  pairs <- rbind(pairs,data.frame(family=labels,change="start",
       before=file.path(folder,families[c("fullpeak","by_date","omission")]),
       after=file.path(folder,families[c("bed_full","by_date_bed","omission_bed")])))
}
pairs <- rbind(pairs,data.frame(family="reads_and_pairs",change="start",
   before="64_atac/read_models/reported",after="64_atac/read_models/bed"))
summaries <- rows <- list()
for (i in seq_len(nrow(pairs))) {
  run <- pairs[i,]
  files <- list.files(run$before,pattern="[.]rds$")
  stopifnot(length(files)>0L,setequal(files,list.files(run$after,pattern="[.]rds$")))
  for (file in files) {
    model <- sub("[.]rds$","",file)
    key <- paste(run$family,model)
    result <- compare_calls(run$before,run$after,model,run$change,run$family)
    summaries[[key]] <- result$summary
    rows[[key]] <- result$crossings
  }
  cat(run$family,length(files),"comparisons\n")
}
summary <- do.call(rbind,summaries)
print(subset(summary,model=="guessed"))
write_precise(summary,file.path(out,"comparisons.tsv"))
write_precise(do.call(rbind,rows),file.path(out,"changed_rows.tsv.gz"))

# 3. The pooled selection diagnostic used a rounded export. Keep
# all changes across the .05 boundary, separate from the independent
# test that selected calls entirely within one date.
rounded <- crossed <- list()
for (folder in c(root,new)) for (region in c("fullpeak","summit","bed_full")) {
  path <- file.path(folder,"models",region)
  table <- read.delim(file.path(path,"de_calls.tsv.gz"),check.names=FALSE)
  expected <- if (region=="summit") summit$rid else full$rid
  stopifnot(identical(table$rid,expected))
  for (field in grep("_padj$",names(table),value=TRUE)) {
    model <- sub("_padj$","",field)
    x <- effects(readRDS(file.path(path,paste0(model,".rds"))))
    stopifnot(identical(table$rid,x$rid))
    selected <- table[[field]]<.05
    i <- which(selected!=x$call)
    key <- paste(folder,region,model)
    rounded[[key]] <- data.frame(folder,region,model,raw=sum(x$call),reported=sum(selected),
                                 added=sum(selected & !x$call),lost=sum(x$call & !selected))
    if (length(i)) crossed[[key]] <- data.frame(folder,region,model,rid=x$rid[i],q=x$q[i],
                                               published=table[[field]][i],lfc=x$lfc[i])
  }
}
write_precise(do.call(rbind,rounded),file.path(out,"quantization.tsv"))
write_precise(do.call(rbind,crossed),file.path(out,"rounded_crossings.tsv.gz"))

# 4. Follow both decisions through held-out date replication.
# These are percentages of the peaks selected in the training date.
held <- list()
for (folder in c(root,new)) for (area in c("replication","replication_bed")) {
  x <- read.delim(file.path(folder,area,"heldout.tsv"))
  held[[paste(folder,area)]] <- data.frame(folder,area,x)
}
write_precise(do.call(rbind,held),file.path(out,"heldout.tsv"))
cat("Saved",nrow(summary),"comparisons and all call changes in",out,"\n")
