# 92_provenance/section_92o3c_assay_inputs.R
# Do the revised overlays leave the underlying assay depths and Hox windows unchanged?
# Unit  a control class and overlay by library, counting rule and duplicate setting
# Inputs  92o3 labels, 92o3b fragment counts, 22b expression and distance codes,
#         25a Hox membership and 25d sample and pair assignments
# Outputs  92_provenance/tables/overlay/variant_territory.tsv and
#          assays/{all_counts.rds,cells.tsv,masks/}, with counts_by_rule.tsv.gz
# Working directory  research/R. Rscript 92_provenance/section_92o3c_assay_inputs.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/library_counts.R")
out <- "92_provenance/tables/overlay"
previous <- "25_assays/tables"
assays <- file.path(out,"assays")
dir.create(file.path(assays,"masks"),recursive=TRUE,showWarnings=FALSE)
meta <- fread(file.path(previous,"library_key.tsv"),colClasses=list(character=c("unit","date")))
territory <- fread(file.path(out,"territory.tsv"))
labels <- paste(rep(class_names,each=4L),rep(overlay_names,8L),sep="__")

# 92o3c.1  Update the overlay field of each territory ---------------------
# Distance and expression codes come directly from 22b. In the companion
# assay assignments the two high bits record Hox neighborhood status.
# Carry these unchanged. The historical identifiers have already been
# computed separately for the same 50 bp bins.
area <- list()
for (chr in mouse_autosomes) {
    x <- readRDS(file.path(out,"labels",paste0(chr,".rds")))
    extra <- readRDS(file.path("22_ubiquitin/tables/labels",paste0(chr,"_extra.rds")))
    old <- as.integer(readRDS(file.path(previous,"masks",paste0(chr,".rds"))))
    stopifnot(all(old%%32L==x$lab*4L+x$historical))
    current <- old%/%32L*32L+x$lab*4L+x$ovl
    stopifnot(all(current%/%4L==old%/%4L))
    saveRDS(as.raw(current),file.path(assays,"masks",paste0(chr,".rds")))
    code <- list(main=x$lab+8L*(x$ovl+4L*(extra$dac+12L*(extra$tierN+6L*extra$tierT))),
                 flank=x$lab2k+8L*x$lab20k,fullx=x$full+8L*x$lab)
    area[[chr]] <- rbindlist(lapply(names(code),function(key) {
        n <- tabulate(code[[key]]+1L,nbins=scheme_sizes[key])
        observed <- which(n>0L)
        data.table(scheme=key,code=observed-1L,bins=n[observed])
    }))
    cat(chr,sum(old!=current),"changed Hox-mask overlay codes\n")
}
new_area <- rbindlist(area)[,.(bins=sum(bins)),by=.(scheme,code)]
write_precise(new_area,file.path(out,"variant_territory.tsv"))
cells <- fread(file.path(previous,"cells.tsv"))
cells[territory,on=.(class=cls,overlay=ovl),bins:=i.bins]
stopifnot(sum(cells[class!="unreadable",bins])==unique(cells$readable_bins))
write_precise(cells,file.path(assays,"cells.tsv"))

# 92o3c.2  Reassemble the 25d comparisons with revised joint assignments ---
# The Hox-only counts and assay metadata do not involve the DiffBind
# overlay. Match each of the five possible counting versions by name.
# Recompute all totals that use the low two overlay bits.
full <- readRDS(file.path(previous,"all_counts.rds"))
count_rows <- rbindlist(lapply(meta$library,function(id) {
    z <- readRDS(file.path(out,"counts",paste0(id,".rds")))$versions
    z[,library:=id]
    z
}))
count_rows[,`:=`(class=class_names[code%/%4L+1L],overlay=overlay_names[code%%4L+1L])]
write_precise(count_rows,file.path(out,"counts_by_rule.tsv.gz"))
stopifnot(nrow(count_rows)==32L*nrow(full),!anyDuplicated(count_rows,by=c("library","version","code")))
for (prefix in c("","dup_")) {
    field <- if (prefix=="") "current" else "raw_current"
    for (i in 1:32) {
        by_code <- count_rows[code==i-1L]
        selected <- by_code[full,on=.(library,version),which=TRUE]
        stopifnot(!anyNA(selected))
        set(full,j=paste0(prefix,labels[i]),value=by_code[[field]][selected])
    }
    for (k in class_names) {
        columns <- paste0(prefix,k,"__",overlay_names)
        totals <- rowSums(full[,..columns])
        stopifnot(all(totals==full[[paste0(prefix,k)]]))
    }
    for (k in overlay_names[-1L]) {
        columns <- paste0(prefix,class_names,"__",k)
        full[,(paste0(prefix,"ov_",k)):=rowSums(.SD),.SDcols=columns]
        full[,(paste0(prefix,"rd_",k)):=rowSums(.SD),.SDcols=columns[1:7]]
    }
}
print(full[assay_sample==TRUE & version=="full",.(libraries=.N,up=sum(ov_up),down=sum(ov_down),
             readable=sum(readable_total)),by=assay])
saveRDS(full,file.path(assays,"all_counts.rds"))
cat("Saved",nrow(full),"assay rows and",nrow(new_area),"joint territory cells in",out,"\n")
