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
reference <- "../reviews/opus_audit/chromhmm/results"
out <- "29_chromhmm/tables"
verify <- file.path(dirname(reference),"verify/results")
# Compare labels and BED identities independently before using the
# measured genomic fractions or comparing the states across matrices.
provenance <- readLines(file.path(reference,"provenance.txt"))
files <- new("copies.tsv")
history <- grep("^[0-9a-f]{32}  /",provenance,value=TRUE)
versions <- fread(text=history,header=FALSE,col.names=c("md5","path"))
compare_tables("29ch01_copies",files[path %in% versions$path,.(path,md5)],versions,"path")
hits <- readLines(file.path(verify,"content_hits.lst"))
stopifnot(length(hits)==5L,all(hits %in% files$path),uniqueN(files[path %in% hits,md5])==1L)
colors <- grep("^cerebellum_late_.*_dense.bed",provenance,value=TRUE)
palettes <- new("models/palettes.tsv")
for (i in seq_along(colors)) {
  field <- strsplit(trimws(colors[i]),"\\s+")[[1]]
  these <- palettes[model==unique(palettes$model)[i]]
  stopifnot(setequal(field[-1L],paste(these$number,these$color,sep=":")))
}
compare_tables("29ch01_states",new("state_summary.tsv"),old("state_summary.tsv"),"state","genome_fraction",1e-15)
compare_tables("29ch01_pairwise",new("state_pairwise_overlap.tsv"),old("state_pairwise_overlap.tsv"),c("a","b"))
contigs <- new("contigs.tsv")
labels <- grep("^chr1:",provenance,value=TRUE)
stopifnot(setequal(strsplit(trimws(labels)," ")[[1]],paste0(contigs$chrom,":",contigs$N)))
header <- grep("^/data/rs_256/genomewide_plots/.*matrix_",provenance,value=TRUE)
expected <- fread(text=gsub("\t"," ",header),header=FALSE,col.names=c("path","rows","n","first","upstream","bin_bp"))
matrices <- new("matrices.tsv",chars="modified")
cols <- names(expected)
compare_tables("29ch01_summary",matrices[,..cols],expected,"path")
cat(nrow(matrices),"heatmaps:",sum(matrices$rows),"matrix rows,",
    format(sum(as.double(matrices$rows)*matrices$n)*1000,scientific=FALSE),"10 bp cells\n")
# Read every saved BED assignment and compare with the actual input.
# Compare the MD5s quoted in the independent row-order check too.
means <- new("matrix_means.tsv")
segments <- new("state_segments.tsv.gz")
coords <- c("chrom","start","end")
profile_checks <- list()
for (i in 1:nrow(matrices)) {
  specification <- matrices[i]
  m <- readRDS(file.path(out,"heatmaps",sub("[.]gz$",".rds",specification$matrix)))
  d <- segments[id==specification$id]
  stopifnot(setequal(m$keys$bed_row,d$row),!anyDuplicated(m$keys$bed_row))
  for (q in coords) stopifnot(identical(m$keys[[q]],d[[q]][m$keys$bed_row]))
  tmp <- tempfile(fileext=".bed")
  fwrite(m$keys[,..coords],tmp,col.names=FALSE,sep="\t")
  values <- means[matrix==specification$matrix]
  stopifnot(identical(values$label,colnames(m$window)),
            max(abs(colMeans(m$centre)-values$centre))<1e-11,
            max(abs(colMeans(m$window)-values$window))<1e-11)
  profile_checks[[i]] <- data.table(matrix=specification$matrix,rows=nrow(m$keys),
         md5=unname(tools::md5sum(tmp)),id=specification$id)
}
check <- rbindlist(profile_checks)
printed <- fread(file.path(verify,"matrix_row_order.txt"),header=FALSE)
stopifnot(all(check$md5[match(basename(printed$V1),check$matrix)]==printed$V2))
print(check[,.(matrices=.N,orders=uniqueN(md5)),by=id])
write_precise(check,"verification/chromatin/fields/29ch02_matrix_order.tsv")
# Prespecified 4-place checks for both historical correlation tables.
for (file in c("matrix_identity.tsv","matrix_identity_bullarda_self.tsv")) {
  y <- record(verify,file)
  fields <- names(y)
  x <- new(file)
  compare_printed(paste0("29ch03_",sub("[.].*","",file)),x[,..fields],y,c("addison","bullarda"),
         "%.4f",quantities=c("spearman","median_ratio"))
}
best <- new("best_heatmap_matches.tsv")
stopifnot(sum(best$agrees)==2L,all(grepl("Ctrl",best$best[grepl("Mut",best$addison)])))
# The source written values are at six significant figures for
# per-sample measurements and five decimals for effects. The date
# strings and library assignments are discrete decisions.
sets <- c("matrix_scale","matrix_scale_addison_s12","matrix_scale_s2")
samples <- new("matrix_assignments.tsv",chars=c("date","old_date"))
estimates <- new("matrix_scale_historical.tsv")
checked <- character()
for (part in sets) {
  y <- record(verify,paste0(part,"_libraries.tsv"),chars="date")
  x <- samples[matrix %in% y$matrix,.(matrix,label,genotype,date=old_date,window,centre)]
  compare_printed(paste0("29ch04_",part,"_samples"),x,y,c("matrix","label"),"%.6g",quantities=c("window","centre"))
  r <- record(verify,paste0(part,".tsv"))
  observed <- estimates[matrix %in% r$matrix]
  compare_printed(paste0("29ch04_",part),observed,r,c("matrix","region"),"%.5f",
         quantities=c("lab_pooled","lab_dated_mean","loo_min","loo_max"))
  checked <- union(checked,r$matrix)
}
current <- new("matrix_scale_corrected.tsv")
fields <- setdiff(names(estimates),"dated")
compare_tables("29ch04_date_impact",current[,..fields],estimates[,..fields],c("matrix","region"),
    c("lab_pooled","lab_dated_mean","loo_min","loo_max"),1e-14)
date <- new("matrix_dates.tsv")
cat(length(checked),"original numerical matrix checks and",nrow(matrices)-length(checked),
    "additional matrices read. Changed individual dates",sum(date$delta!=0),
    "maximum",max(abs(date$delta)),"sign changes",sum(sign(date$log2_change_current)!=sign(date$log2_change_initial)),"\n")
# Directly recalculate every omitted-library contrast using total
# signals and group sizes, instead of dropping individual rows.
omitted <- new("matrix_omissions.tsv")
all <- melt(samples[,.(matrix,label,genotype,window,centre)],id.vars=c("matrix","label","genotype"),
           variable.name="region",variable.factor=FALSE)
all[,predicted:=log2((sum(value[genotype=="mut"])-value*(genotype=="mut"))/
      (sum(genotype=="mut")-(genotype=="mut")))-log2((sum(value[genotype=="ctrl"])-value*(genotype=="ctrl"))/
      (sum(genotype=="ctrl")-(genotype=="ctrl"))),by=.(matrix,region)]
compare_tables("29ch04_omissions",all[,.(matrix,region,omitted=label,log2_change=predicted)],omitted,
   c("matrix","region","omitted"),"log2_change",1e-12,thresholds=list(log2_change=0))
