# 92_provenance/section_92r4_sheet_versions.R
# Which libraries and study design are present in the laboratory contrast files?
# Unit  one declared sample or assay file, compared with a saved DiffBind object
# Inputs  DPA sample sheets, MeCP2 sample summaries and two saved DBA objects
# Outputs  92_provenance/tables/read_scope/{sheets,sheet_members,p12_sources,
#          mecp2_samples,mecp2_design,mecp2_columns}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92r4_sheet_versions.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
lab <- "/data2/rs_256/workdir/DPA"
out <- "92_provenance/tables/read_scope"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
sources <- list.files(file.path(lab,"samplesheets"),"[.]csv$",full.names=TRUE)
mecp2 <- file.path(lab,"MeCP2")
objects <- c(P12="MeCP2_P12_260528/diffbind_object.rds",P13="MeCP2_P13/diffbind_meCP2_object.rds")

# 92r4.1  Distinguish a declared library from a present alignment ----------
# Preserve the source column order. A sheet without Peaks can describe a
# user-supplied peak set. Empty paths never count as available files.
read_sheet <- function(path) {
    x <- fread(path,colClasses="character",strip.white=FALSE,na.strings=NULL)
    field <- function(name,absent="") if (name %in% names(x)) x[[name]] else rep(absent,nrow(x))
    data.table(file=basename(path),sample=field("SampleID"),row=seq_len(nrow(x))+1L,
               condition=field("Condition","?"),bam=trimws(field("bamReads")),
               peak=trimws(field("Peaks")))
}
samples <- rbindlist(lapply(sources,read_sheet))
samples[,`:=`(bam_found=nzchar(bam) & file.exists(bam),peak_found=nzchar(peak) & file.exists(peak))]
inventory <- samples[,.(rows=.N,bam_on_EC2=sum(bam_found),peaks_on_EC2=sum(peak_found)),by=file]
print(inventory[bam_on_EC2!=rows | peaks_on_EC2!=rows])
write_precise(inventory,file.path(out,"sheets.tsv"))
write_precise(samples,file.path(out,"sheet_members.tsv"))
write_precise(samples[,.N,by=.(file,condition)],file.path(out,"conditions.tsv"))

# 92r4.2  Match FASTQ lane identifiers separately from sample labels -------
# The earlier P12 peaks and later BAMs can share a replicate name without
# sharing a sequencing lane. Keep the two suffixes separate.
run_label <- function(path) {
    match <- regexpr("(?<=_)S[0-9]+_L[0-9]+(?=_)",path,perl=TRUE)
    ifelse(match<0L,NA_character_,substring(path,match,match+attr(match,"match.length")-1L))
}
p12 <- samples[file=="P12_K119ubsamples_instance.csv",
                   .(sample,bam=basename(bam),peaks=basename(peak))]
p12[,`:=`(bam_run=run_label(bam),peak_run=run_label(peaks))]
p12[,same:=bam_run==peak_run]
print(p12[,.(sample,bam_run,peak_run,same)])
write_precise(p12,file.path(out,"p12_sources.tsv"))

# 92r4.3  Separate recorded ages and preparations in the MeCP2 folder -----
# Normalized CSVs have six non-sample fields. The older reports have
# either a smaller summary or their own sample-sheet identifiers.
csv <- Sys.glob(file.path(mecp2,"*","*.csv"))
named <- rbindlist(lapply(csv,function(path) {
    header <- names(fread(path,nrows=0L))
    if (endsWith(path,"_normalized_counts.csv")) {
        names <- header[-seq_len(6L)]
        source <- "counts"
    } else if ("SampleID" %in% header) {
        names <- fread(path,colClasses="character")$SampleID
        source <- "sheet"
    } else return(NULL)
    data.table(file=path,source=source,column=seq_along(names),sample=names)
}))
small <- Sys.glob(file.path(mecp2,"*","diffbind_samples_summary.txt"))
summary <- rbindlist(lapply(small,function(path) {
    lines <- trimws(readLines(path,warn=FALSE))
    data.table(file=path,summary=paste(lines[nzchar(lines)],collapse=" | "))
}))
print(named[,.N,by=.(file,source)])
write_precise(named,file.path(out,"mecp2_samples.tsv"))
write_precise(summary,file.path(out,"mecp2_summary.tsv"))

# 92r4.4  Inspect the saved fits without altering either analysis ---------
# A treatment column or replicate number does not make it a model term.
# The design below is the one serialized in each original object.
measures <- columns <- list()
for (stage in names(objects)) {
    file <- file.path(mecp2,objects[stage])
    cat(format(Sys.time()),file,"\n")
    o <- readRDS(file)
    stopifnot(inherits(o,"DBA"),length(o$contrasts)==1L)
    comparison <- o$contrasts[[1L]]
    normalized <- o$norm$DESeq2
    columns[[stage]] <- as.data.table(t(o$class[c("ID","Condition","Replicate","Treatment"),,drop=FALSE]))
    measures[[stage]] <- data.table(file,kind=paste(class(o),collapse=","),
           fields=paste(head(names(o),60),collapse=" "),design=format(o$design),
           contrast=paste(names(comparison),collapse=" "),first=comparison$name1,second=comparison$name2,
           normalization=paste(names(o$norm),collapse=" "),method_fields=paste(names(normalized),collapse=" "),
           library_method=normalized$lib.method,normalization_method=normalized$norm.method,
           minimum=o$minOverlap,config_design=o$config$design)
    rm(o)
    invisible(gc(FALSE))
}
design <- rbindlist(measures,idcol="stage")
sample_columns <- rbindlist(columns,idcol="stage")
print(design[,.(stage,design,first,second,minimum,library_method,normalization_method)])
print(sample_columns)
write_precise(design,file.path(out,"mecp2_design.tsv"))
write_precise(sample_columns,file.path(out,"mecp2_columns.tsv"))
cat("Saved sample and design records in",out,"\n")
