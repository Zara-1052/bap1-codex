# 91_alignment/section_91c_fragment_filters.R
# Where do low-quality mappings and repeated fragments contribute signal?
# Unit  one fragment assigned to a chromatin class, 1 Mb bin and consensus site
# Inputs  91a registry and panels, laboratory pairs from 91b, public parquets
#         and independent labels from chapter 22
# Outputs  91_alignment/tables/filters/, quiet_bp.tsv and site_exclusions.tsv
# Working directory  research/R. Rscript 91_alignment/section_91c_fragment_filters.R

source("91_alignment/filter_counts.R")
# BAP1_PEAK_START=workbook selects the corrected labels from 92o3.
# Raw laboratory counts and sample definitions stay on their original paths.
source("92_provenance/overlay_paths.R")
original_panel <- "91_alignment/tables"
out <- if (workbook_start) file.path(overlay_root,"alignment") else original_panel
where <- file.path(out,"filters")
labels_dir <- file.path(overlay_root,"labels")
masks <- c("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed",
           "/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed")
libraries <- fread(file.path(original_panel,"libraries.tsv"),colClasses="character")
models <- fread(file.path(original_panel,"model_columns.tsv"),colClasses="character")
target <- Sys.getenv("AUDIT_FILTER_IDS","")
workers <- as.integer(Sys.getenv("AUDIT_FILTER_WORKERS","2"))
dir.create(where,recursive=TRUE,showWarnings=FALSE)

# 91c.1  What did a single replicate contribute? ----------------------------
# For a class count, filter MAPQ then collapse duplicates. For the site
# emulation the original audit collapsed duplicates first. Preserve both
# operations. A single molecule can overlap more than one tested site.
example <- libraries[lib=="H2AK119ubLateCtrl1"]
probe <- as.data.table(read_parquet(example$path,c("ch","left","span","mapq"),row_groups=0L))
setorder(probe,ch,left,span)
probe <- head(probe,10000L)
probe[,midpoint:=left+span%/%2L]
members <- class_members(probe$mapq,as.numeric(probe$left)*65536+probe$span)
print(head(probe))
print(lengths(members))

# 91c.2  Available quiet territory by chromosome ---------------------------
# The Cre and laboratory blacklists exclude quiet bins even within an
# otherwise readable region. Retain the unmasked labels for class shares.
exclusions <- rbindlist(lapply(masks,read_bed))
labels <- lapply(mouse_autosomes,read_labels,directory=labels_dir,exclusions=exclusions)
territory <- rbindlist(lapply(seq_along(labels),function(j) {
    code <- labels[[j]]
    n <- (length(code)*bin_bp)%/%1000000L+1L
    quiet <- which(as.integer(code)>=32L)-1L
    data.table(chrom=mouse_autosomes[j],mb=0:(n-1L),
        quiet_bp=tabulate((quiet*bin_bp)%/%1000000L+1L,nbins=n)*bin_bp)
}))
print(territory[chrom=="chr8" & mb %between% c(29,43)])
write_precise(territory,file.path(out,"quiet_bp.tsv"))

# 91c.3  Preserve original site indices after dropping unplaced contigs ----
panels <- setNames(lapply(unique(models$run),function(run) {
    z <- fread(file.path(original_panel,"sites",paste0(run,".tsv.gz")))
    if (workbook_start) {
        # All other target sets already subtract one in 91a. The adult
        # H2AK119ub full-peak BEDs copy the workbook's inclusive endpoints.
        # Preserve site IDs and as-supplied starts for the site joins.
        if (run=="adultub_fullpeak") z[,start0:=start-1L]
        dir.create(file.path(out,"sites"),showWarnings=FALSE)
        write_precise(z,file.path(out,"sites",paste0(run,".tsv.gz")))
    }
    z[,code_chr:=match(chrom,chrom_names)]
    z
}),unique(models$run))
dropped <- rbindlist(lapply(panels,function(z) z[is.na(code_chr)]),idcol="run",fill=TRUE)
write_precise(dropped,file.path(out,"site_exclusions.tsv"))
print(dropped[, .N,by=.(run,call)])
panels <- lapply(panels,function(z) z[!is.na(code_chr)])
libraries[models,on="lib",model:=i.run]
if (nzchar(target)) {
    selected <- strsplit(target,",",fixed=TRUE)[[1]]
    stopifnot(all(selected %in% libraries$lib),!anyDuplicated(selected))
    libraries <- libraries[match(selected,lib)]
}

# 91c.4  Save the ten class filters and seven site filters separately ------
# Example after processing a library
# readRDS("91_alignment/tables/filters/H2AK119ubLateCtrl1.rds")$classes
measured <- parallel::mclapply(seq_len(nrow(libraries)),function(i) {
    info <- libraries[i]
    panel <- if (!is.na(info$model)) panels[[info$model]] else NULL
    measure_thresholds(info,labels,panel,where)
},mc.cores=workers,mc.preschedule=FALSE)
bad <- !vapply(measured,is.data.frame,TRUE)
if (any(bad)) {print(libraries[bad]);print(measured[[which(bad)[1]]]);stop("Incomplete fragment assignment")}
print(rbindlist(measured)[,.(lib,n_pairs_autosomal,frac_mapq_lt15,dup_frac_allmapq)])
cat("Saved",length(measured),"library-level measurements in",where,"\n")
