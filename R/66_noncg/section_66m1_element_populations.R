# 66_noncg/section_66m1_element_populations.R
# Which changing ATAC, H3K27ac and H2AK119ub elements support both DNA zones?
# Unit  a tested summit, including the 401 bp center and two 1.5 kb flanks
# Inputs  40a both floating and integer DNA profiles and support, 03b signal panels
# Outputs  66_noncg/spatial/{intervals.rds,GST.rds,groups.rds,packed/,exact/} and
#          66_noncg/tables/spatial_{support,groups}.tsv
# Working directory  research/R. Rscript 66_noncg/section_66m1_element_populations.R

suppressPackageStartupMessages(library(data.table))
source("shared/measurements.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/spatial"
dir.create(out,showWarnings = FALSE)
tables <- "66_noncg/tables"
panels <- "40_spatial/panels"
assays <- c("atac","ac","ub")
metadata <- fread("01_measurements/tables/evoc_samples.tsv")
gst <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv",colClasses = c(batch = "character"))[mark == "gst"]
np <- reticulate::import("numpy",convert = FALSE)
stopifnot(identical(which(metadata$stage == "adult" & metadata$condition == "control"),9:12),
          identical(which(metadata$stage == "adult" & metadata$condition == "mutant"),13:16))

# 66m1.1  Restore both 40a releases before applying sign gates
# The 13:39 interval export used the earlier floating-point subtraction.
# Reconstruct that calculation and the later 13:53 version separately.
# Each site was first combined over common CpGs within one biological
# pool. The adult contrast is the mean of four mutants minus four controls.
mean_four <- function(y,ids) {
    x <- float32(y[,ids])
    float32(float32(float32(x[,1] + x[,2]) + x[,3]) + x[,4]) / 4
}
anchors <- packed <- exact <- list()
for (name in assays) {
    info <- as.data.table(readRDS(file.path(panels,paste0(name,"_metadata.rds"))))
    measurements <- readRDS(file.path("40_spatial/historical",paste0(name,"_floating.rds")))
    integer_profile <- readRDS(file.path(panels,paste0(name,"_percent.rds")))
    d <- info[,.(chrom,row,direction,center,selected,isolated,tss_dist,cgi,wt_active_enh,protein_body,
                 n_core,n_flank,Fold,assay = name)]
    stopifnot(!anyDuplicated(d$row))
    stored <- copy(d)
    direct <- copy(d)
    for (zone in c("core","flank")) for (mark in c("mc","hmc")) {
        y <- measurements[[zone]][[mark]]
        stopifnot(identical(colnames(y),metadata$sample_id))
        delta <- float32(mean_four(y,13:16) - mean_four(y,9:12))
        field <- paste(zone,mark,sep = "_")
        d[, (field) := delta]
        current <- integer_profile[[zone]][[mark]]
        stored[, (field) := float32(mean_four(current,13:16) - mean_four(current,9:12))]
        # The denominator is the same in all four pools. Subtract the
        # integer sums before dividing to prevent spurious changes at zero.
        count <- d[[paste0("n_",zone)]]
        milli <- round(current * count * 10)
        diff <- rowSums(milli[,13:16]) - rowSums(milli[,9:12])
        direct[, (field) := diff / ifelse(count > 0L,40 * count,NA_real_)]
    }
    anchors[[name]] <- d
    packed[[name]] <- stored
    exact[[name]] <- direct
}
all <- rbindlist(anchors)
support <- all[,.(tested = .N,selected = sum(selected),unpaired = sum(n_core == 0L | n_flank == 0L)),
               by = .(assay,direction)]
print(support)
write_precise(support,file.path(tables,"spatial_support.tsv"))
target <- all[selected == TRUE]
target[, id := .I-1L]
stopifnot(!anyDuplicated(target,by = c("row","assay")),!anyNA(target[,.(core_mc,core_hmc,flank_mc,flank_hmc)]))
saveRDS(target,file.path(out,"intervals.rds"))

# 66m1.2  Retain subsets with thirty or more peaks in their own direction
# Some subsets use observed DNA responses. Conditioning on their sign is
# descriptive and cannot provide independent confirmation of that sign.
select_groups <- function(x,keep_float32 = TRUE) {
    filters <- list(all = rep(TRUE,nrow(x)),isolated = x$isolated,distal = x$tss_dist > 2000L & !x$cgi,
        enhancer = x$wt_active_enh,CpG_island = x$cgi,proximal = x$tss_dist <= 2000L,outside = !x$protein_body,
        hcoreup_flankdown = x$core_hmc > 0 & x$flank_hmc < 0,hcoredown_flankup = x$core_hmc < 0 & x$flank_hmc > 0,
        hcoreup_mcoreup = x$core_hmc > 0 & x$core_mc > 0,hcoredown_mcoredown = x$core_hmc < 0 & x$core_mc < 0)
    avg <- if (keep_float32) function(z) as.numeric(reticulate::py_to_r(np$mean(np$array(z,dtype = "float32")))) else mean
    result <- list()
    for (label in names(filters)) {
        d <- x[which(filters[[label]])]
        if (nrow(d) < 30L) next
        key <- paste(d$assay[1],d$direction[1],label)
        info <- d[,.(assay = assay[1],group = direction[1],subset = label,n = .N,
                 core_mc = avg(core_mc),core_hmc = avg(core_hmc),flank_mc = avg(flank_mc),flank_hmc = avg(flank_hmc))]
        result[[key]] <- list(info = info,id = d$id)
    }
    result
}
groups <- list()
for (name in assays) for (label in c("gain","loss","other")) {
    groups <- c(groups,select_groups(target[assay == name & direction == label]))
}
stopifnot(!anyDuplicated(names(groups)))
saveRDS(groups,file.path(out,"groups.rds"))
group_table <- rbindlist(lapply(groups,"[[","info"))
print(group_table[assay == "atac" & subset == "all"])
write_precise(group_table,file.path(tables,"spatial_groups.tsv"))

# 66m1.3  Record which sign gates depend on the version of the parent
# Both branches use the later recovered thousandths. The packed version
# retains the original float32 transfer. The exact version uses integer sums.
changes <- list()
for (version in c("packed","exact")) {
    input <- if (version == "packed") packed else exact
    revised <- rbindlist(input)[selected == TRUE]
    revised[, id := .I-1L]
    for (field in setdiff(names(target),c("core_mc","core_hmc","flank_mc","flank_hmc"))) {
        stopifnot(identical(target[[field]],revised[[field]]))
    }
    revised_groups <- list()
    for (name in assays) for (label in c("gain","loss","other")) {
        revised_groups <- c(revised_groups,select_groups(revised[assay == name & direction == label],version == "packed"))
    }
    stopifnot(identical(names(groups),names(revised_groups)))
    directory <- file.path(out,version)
    dir.create(directory,showWarnings = FALSE)
    saveRDS(revised,file.path(directory,"intervals.rds"))
    saveRDS(revised_groups,file.path(directory,"groups.rds"))
    write_precise(rbindlist(lapply(revised_groups,"[[","info")),file.path(directory,"spatial_groups.tsv"))
    for (label in names(groups)) {
        a <- groups[[label]]$id
        b <- revised_groups[[label]]$id
        i <- c(setdiff(a,b),setdiff(b,a)) + 1L
        if (!length(i)) next
        profile <- c("core_mc","core_hmc","flank_mc","flank_hmc")
        after <- revised[i,..profile]
        setnames(after,paste0(profile,"_new"))
        changes[[paste(version,label)]] <- cbind(data.table(version,subset = groups[[label]]$info$subset,
                retained = target$id[i] %in% b),target[i,.(id,chrom,row,center,assay,direction)],
                target[i,..profile],after)
    }
}
switched <- rbindlist(changes)
print(switched[,.N,by = .(version,assay,subset,retained)])
write_precise(switched,file.path(tables,"spatial_membership_changes.tsv"))

# 66m1.4  Subtract nested windows to recover disjoint GST signals
# Multiply each full-width mean by its width before subtraction. The
# earlier ATAC-only call failed on the missing H3K27ac arm. Keep all arms.
measure_signal <- function(name) {
    d <- target[assay == name]
    windows <- list()
    for (zone in c("core","near","local")) {
        raw <- read_panel(name,zone)
        index <- match(d$row,raw$row)
        stopifnot(!anyNA(index),!anyDuplicated(raw$row),all(raw$chrom[index] == d$chrom),
                  all(raw$center[index] == d$center))
        width <- raw$end[index] - raw$start[index]
        windows[[zone]] <- as.matrix(raw[index,gst$track,drop = FALSE]) * width
    }
    list(core = windows$core/401,inner = (windows$near-windows$core)/600,flank = (windows$local-windows$near)/3000)
}
profiles <- lapply(assays,measure_signal)
signal <- lapply(c("core","inner","flank"),function(label) {
    x <- do.call(rbind,lapply(profiles,"[[",label))
    stopifnot(nrow(x) == nrow(target),min(x) > -1e-4)
    x[x < 0] <- 0
    x
})
names(signal) <- c("core","inner","flank")
saveRDS(list(signal = signal,tracks = gst),file.path(out,"GST.rds"))
cat("Saved",nrow(target),"selected summits and",length(groups),"tested subsets in",out,"\n")
