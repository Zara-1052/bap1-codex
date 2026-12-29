# 66_noncg/section_66o1_ATAC_inputs.R
# Which DNA and chromatin observations can enter a GST prediction at ATAC sites?
# Unit  one selected accessible interval, disjoint zone and genotype
# Inputs  66m1 selected sites, 66l2 pooled CH, 03b signal and 40a repaired CG arrays
# Outputs  66_noncg/tables/calibration_{loci.rds,tracks.tsv,support.tsv}
# Working directory  research/R. Rscript 66_noncg/section_66o1_ATAC_inputs.R

suppressPackageStartupMessages(library(data.table))
source("shared/measurements.R")
source("shared/precision.R")
source("66_noncg/element_calibration.R")
setDTthreads(1L)
out <- "66_noncg/tables"
peaks <- readRDS("66_noncg/spatial/intervals.rds")[assay == "atac"]
loci <- peaks[,.(id,row,chrom,center,direction,isolated,tss_dist,cgi,wt_active_enh,protein_body,Fold)]
stopifnot(!anyDuplicated(loci$id),!anyDuplicated(loci$row),all(loci$id == seq_len(nrow(loci))-1L))
combined <- readRDS(file.path(out,"combined_intervals.rds"))
meta <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv",colClasses = c(batch = "character"))
tracks <- meta[stage == "adult" & role == "primary" & mark %in% calibration_marks]
width <- c(core = 401,flank = 3000)
write_precise(tracks,file.path(out,"calibration_tracks.tsv"))
print(tracks[,.N,by = .(mark,condition)])

# 66o1.1  Join by the original summit and the separate combined-track ID
# Only group labels defined independently of the CG sign enter calibration.
# The CG measurements in the 14:01 fit came from the later 40a release.
sources <- lapply(c("core","near","local"),function(zone) {
    panel <- read_panel("atac",zone)
    i <- match(loci$row,panel$row)
    stopifnot(!anyNA(i),!anyDuplicated(panel$row),all(panel$center[i] == loci$center))
    panel[i,c("nref",tracks$track),drop = FALSE]
})
names(sources) <- c("core","near","local")
reference <- list(core = sources$core$nref,flank = sources$local$nref-sources$near$nref)
support <- readRDS("40_spatial/panels/atac_metadata.rds")
percent <- readRDS("40_spatial/panels/atac_percent.rds")
i <- match(loci$row,support$row)
stopifnot(all(support$selected[i]),all(support$center[i] == loci$center))
core <- combined[feature == "core"]
left <- combined[feature == "left"]
right <- combined[feature == "right"]
for (d in list(core,left,right)) stopifnot(!anyDuplicated(d$row),setequal(d$row,loci$id))
core <- core[match(loci$id,row)]
left <- left[match(loci$id,row)]
right <- right[match(loci$id,row)]
stopifnot(all(core$start == loci$center-200L),all(core$end == loci$center+201L),
          all(left$start == loci$center-2000L),all(right$end == loci$center+2001L))

# 66o1.2  Compute group-average methylation and density per kilobase
# For CG, multiply the common-site fraction by the number of reference
# CpGs. For CH, divide the measured sum directly by the genomic width.
# A missing CH rate remains missing even when the estimated density is zero.
contexts <- c("CAC","CA","CTC","CC")
checks <- list()
for (zone in calibration_zones) {
    kb <- width[zone]/1000
    ncg <- peaks[[paste0("n_",zone)]]
    nref <- reference[[zone]]
    stopifnot(all(nref >= ncg),all(ncg > 0L))
    amount <- function(field) {
        if (zone == "core") core[[field]] else left[[field]] + right[[field]]
    }
    for (group in calibration_groups) {
        prefix <- paste(zone,group,sep = "_")
        positions <- if (group == "ctrl") 9:12 else 13:16
        profile <- list(zone = rep(if (zone == "core") 0L else 1L,nrow(peaks)),ncg = ncg/kb,nref = nref/kb)
        for (mark in c("mc","hmc")) {
            signal <- float32(percent[[zone]][[mark]][i,positions])
            mean <- Reduce("+",as.list(as.data.frame(signal))) / 4 / 100
            name <- if (mark == "mc") "mCG" else "hCG"
            profile[[name]] <- mean
            profile[[paste0("d",name)]] <- mean * profile$nref
        }
        for (name in contexts) {
            sites <- amount(paste0(name,"_n"))
            total <- amount(paste(name,group,sep = "_"))
            stopifnot(all(total >= -1e-6),all(total <= sites+1e-6))
            profile[[paste0("n",name)]] <- sites/kb
            profile[[name]] <- total / ifelse(sites > 0L,sites,NA_real_)
            profile[[paste0("d",name)]] <- total/kb
            checks[[paste(prefix,name)]] <- data.table(zone,group,context = name,n = nrow(peaks),
                   n_missing = sum(sites == 0),n_measured = sum(sites),reference_CpG = sum(nref),common_CpG = sum(ncg))
        }
        loci[, (paste(prefix,names(profile),sep = "_")) := profile]
    }
}
print(rbindlist(checks)[context == "CAC"])
write_precise(rbindlist(checks),file.path(out,"calibration_support.tsv"))

# 66o1.3  Sum the primary signals in recorded library order
# Clip tiny negative flank residuals only after subtracting the nested
# signals. Retain every primary GST value for the matched comparison.
for (mark_id in calibration_marks) for (group in calibration_groups) {
    columns <- tracks[mark == mark_id & condition == group,track]
    ctrl <- as.matrix(sources$core[,columns,drop = FALSE])
    flank <- (as.matrix(sources$local[,columns,drop = FALSE])*4001 -
              as.matrix(sources$near[,columns,drop = FALSE])*1001)/3000
    stopifnot(min(flank) > -1e-5,length(columns) > 0L)
    flank[flank < 0] <- 0
    for (zone in calibration_zones) {
        x <- if (zone == "core") ctrl else flank
        field <- paste(zone,group,mark_id,sep = "_")
        loci[, (field) := Reduce("+",as.list(as.data.frame(x))) / length(columns)]
        if (mark_id == "gst") {
            stopifnot(length(columns) == 7L)
            loci[, (paste(zone,columns,sep = "_")) := as.list(as.data.frame(x))]
        }
    }
}
print(loci[1:3,.(chrom,center,core_ctrl_mCG,core_ctrl_dmCG,core_ctrl_dCAC,core_ctrl_gst)])
saveRDS(loci,file.path(out,"calibration_loci.rds"))
cat("Saved",nrow(loci),"loci and",ncol(loci),"fields in",out,"\n")
