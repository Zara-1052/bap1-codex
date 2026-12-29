# Rscript verification/contacts/check_39w1.R
# Names, overlap flags and the full bin design must be exact.
# File sizes, count totals, balancing settings and panel membership
# are checked independently of effect estimates.
source("verification/contacts/compare.R")
source("shared/formats.R")
folder <- "39_trans/tables/zhao"
old <- "../reviews/opus_audit/astra_trans"
v <- "verification/contacts"
design <- readRDS(file.path(folder,"design.rds"))
reference <- read_npz(file.path(old,"results/design.npz"))
before <- fread(file.path(old,"results/windows.tsv"))
w <- fread(file.path(folder,"windows.tsv"))
checks <- list()
checks$windows <- check_columns(w,before,"source workbooks and windows",keys=c("panel","row"))
checks$coordinates <- check_columns(design$bins,list(chrom=reference$chrom,start=reference$start),"all 100 kb bins")
for (name in names(design$valid)) {
    checks[[name]] <- check_columns(data.table(member=design$valid[[name]]),
        list(member=reference[[paste0("mask__",name)]]),paste(name,"bin membership"))
}
for (name in colnames(design$fraction)) {
    checks[[name]] <- check_columns(data.table(bases=design$fraction[,name]),
        list(bases=reference[[paste0("panel__",name)]]),paste(name,"panel fraction"))
}
panels <- fread(file.path(folder,"panels.tsv"))
p <- panels[mask=="merged"][match(c("enh","gene","lab"),name)]
log <- readLines(file.path(old,"logs/panel_overlap.log"))
stopifnot(sprintf("usable bins enh %d gene %d lab %d",p$usable[1],p$usable[2],p$usable[3]) %in% log,
          sprintf("usable bins shared enh&gene %d enh&lab %d",p$shared_enh[2],p$shared_enh[3]) %in% log,
          sprintf("chromosomes with usable enh bins %d gene %d",p$chromosomes[1],p$chromosomes[2]) %in% log)
versions <- jsonlite::read_json(file.path(old,"results/library_meta.json"))
metadata <- attributes <- list()
for (id in names(versions)) {
    z <- versions[[id]]
    metadata[[id]] <- data.table(library=id,file=z$path,total=z$sum,pixels=z$nnz,storage=z$storage,bytes=z$size)
    stopifnot(z$bin_size==1e5)
    for (key in names(z$weight_attrs)) {
        value <- z$weight_attrs[[key]]
        ref <- if (value %in% c("True","False")) as.numeric(value=="True") else as.numeric(value)
        measured <- as.numeric(design$attributes[[id]][[key]])
        stopifnot(length(measured)==1L,isTRUE(all.equal(measured,ref,tolerance=1e-14)))
        attributes[[length(attributes)+1L]] <- data.table(library=id,key,ref,measured)
    }
}
checks$attributes <- check_columns(design$samples,rbindlist(metadata),"Cooler metadata","library")
write_precise(rbindlist(attributes),file.path(v,"39w1_attributes.tsv"))
support <- paste(readLines(file.path(old,"logs/counts_part1.log")),collapse="\n")
for (i in seq_len(nrow(panels))) {
    txt <- with(panels[i],sprintf("panel %s mask %s bins touched %d usable %d bp retained %.0f bp total %.0f",
                                  name,mask,touched,usable,retained_bp,total_bp))
    if (!grepl(txt,support,fixed=TRUE)) stop(txt)
}
walk <- w[order(panel,chrom,start)]
walk[,gap := start-shift(end),by=.(panel,chrom)]
print(walk[,.(n=.N,touch=sum(gap==0,na.rm=TRUE),overlap=sum(gap<0,na.rm=TRUE)),by=panel])
stopifnot(sum(walk$gap==0,na.rm=TRUE)==195L,!any(walk$gap<0,na.rm=TRUE))
write_comparisons(checks,"39w1.tsv")
