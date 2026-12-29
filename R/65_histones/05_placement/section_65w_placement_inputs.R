# 65_histones/05_placement/section_65w_placement_inputs.R
# Which regions entered the historical cross-age and H2A.Z tests?
# Unit    Staged BED rows, reduced background regions and unmasked queries.
# Inputs  The developmental H2AK119ub uploads and H2A.Z consensus,
#         genotype tables, adult H2AK119ub BEDs and mm10 study mask.
# Outputs 65_histones/05_placement/tables/{H2AZ,S1G_candidate}.rds,
#         source_files.tsv, staging.tsv and genotype_assignments.tsv.gz.
# From research/R in mariner_env run
# Rscript 65_histones/05_placement/section_65w_placement_inputs.R

source("31_panels/panel_intervals.R")
source("shared/precision.R")
out <- "65_histones/05_placement/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
lab <- "/data2/rs_256/workdir"
consensus <- file.path(lab,"Func_annotation_v2/subtracted_bedfiles/consensus")
age_inputs <- file.path(lab,"overlap/ub_histone_peaks/fullpeak_rerun")
development <- file.path(consensus,"H2Az/development")
genotype <- file.path(consensus,"H2Az/genotype")
adult <- file.path(consensus,"adult_DPA")
mask_file <- file.path(lab,"Func_annotation_v2/mm10_permutation_mask.bed")
mask <- read_autosomes(mask_file)
sources <- mask_file

# 1. Keep the incoming coordinates unchanged to isolate the placement
# error. The original pipeline treated these columns as BED. Conversion
# from inclusive DiffBind starts is a separate question in 65t.
stage <- function(d) {
  x <- as.data.table(d)[chrom %in% autosomes]
  x[order(chrom,start,end)]
}
read_bed <- function(path) {
  sources <<- c(sources,path)
  d <- fread(path,header=FALSE,select=1:3,col.names=bed_key,quote="",showProgress=FALSE)
  d <- d[chrom %in% autosomes]
  stopifnot(all(d$start>=0),all(d$end>d$start))
  stage(d)
}
age <- list(fullpeak=list(),universe=list())
age_groups <- c("Dev","GenoEarly","GenoLate")
for (group in age_groups) {
  suffix <- if (group=="Dev") "261012.bed" else ".bed"
  file <- function(type) file.path(age_inputs,paste0("H2Aub",group,type,suffix))
  age$fullpeak[[paste0(group,"_up")]] <- read_bed(file("SigUp"))
  age$fullpeak[[paste0(group,"_dn")]] <- read_bed(file("SigDown"))
  age$universe[[group]] <- read_bed(file("All"))
}
print(head(age$fullpeak$Dev_dn))

# 2. The H2A.Z developmental files provide full peaks and summits.
# The two directional groups share the union of control and mutant
# developmental BEDs as a candidate placement space.
z <- list(fullpeak=list(),summit=list(),universe=list())
dev <- data.frame(key=c("devH2Az","devH2Azac","devH2Azub"),
    summit=c("H2Az","H2Azac","H2Azub"),full=c("H2Az","H2AzAc","H2AzUb"),
    background=c("H2AZ","H2AZac","H2AZub"))
for (i in seq_len(nrow(dev))) {
  mark <- dev[i,]
  for (label in c("up","down")) {
    name <- paste0(mark$key,if (label=="up") "_up" else "_dn")
    file <- function(prefix) file.path(development,paste0(prefix,"_",label,".bed"))
    z$summit[[name]] <- read_bed(file(paste0("Summits_",mark$summit)))
    z$fullpeak[[name]] <- read_bed(file(paste0("Fullpeak_",mark$full)))
  }
  path <- file.path(development,paste0(mark$background,c("_ctrl_dev.bed","_mut_developmental.bed")))
  z$universe[[mark$key]] <- stage(merge_bed(rbindlist(lapply(path,read_bed))))
}

# 3. The early and late genotype contrasts contain one summit per
# row. Several summits can belong to one full peak. Reduce duplicate
# full intervals after selecting a sign, keeping summits separate.
files <- c(geH2Az="H2Az early/Fullpeak_expanded_H2Az_early.txt",
    geH2Azac="H2AzAC early/Fullpeak_expanded_H2Azac_early.txt",
    geH2Azub="H2AzUB early/260125_expanded_H2Azub_early.txt",
    glH2Az="H2Az late/Fullpeak_expanded_H2Az_late.txt",
    glH2Azac="H2AzAC late/Fullpeak_expanded_H2Azac_late.txt",
    glH2Azub="H2AzUB late/260125_expanded_H2Azub_late.txt")
assignments <- list()
for (key in names(files)) {
  path <- file.path(genotype,files[[key]])
  sources <- c(sources,path)
  x <- fread(path,header=TRUE,sep="\t",select=c(1:3,6:8,12L,14L),quote="",showProgress=FALSE)
  setnames(x,c("chrom","start","end","peak_chr","peak_start","peak_end","Fold","FDR"))
  x[,source_row:=.I]
  x[,assay:=key]
  # The build script coerced fields to numeric in awk. Missing
  # coordinates occur in separate rows and do not define a full BED.
  x[,direction:=ifelse(!is.na(FDR) & FDR<.05 & Fold>0,"up",
                ifelse(!is.na(FDR) & FDR<.05 & Fold<0,"dn","other"))]
  full <- x[,.(chrom=peak_chr,start=peak_start,end=peak_end)]
  for (label in c("up","dn")) {
    selected <- which(x$direction==label)
    name <- paste0(key,"_",label)
    z$summit[[name]] <- stage(x[selected, ..bed_key])
    z$fullpeak[[name]] <- unique(stage(full[selected]),by=bed_key)
  }
  z$universe[[key]] <- stage(merge_bed(stage(full)))
  assignments[[key]] <- x
}
write_precise(rbindlist(assignments),file.path(out,"genotype_assignments.tsv.gz"))

# 4. The adult ubiquitin footprint uses gains, losses and invariant
# full peaks, even for the shorter summit comparison.
# Original adult_DPA paths were reorganized after the 260818 run.
# Use the retained default summits, full peaks and October all-peak
# table. Verify exact row identity against the August staged sets.
ub <- function(label) file.path(adult,"fullpeak_summits",paste0("adult_H2AK119ub_fullpeak_",label,".bed"))
for (label in c("up","down")) {
  name <- if (label=="up") "glK119ub_up" else "glK119ub_dn"
  z$summit[[name]] <- read_bed(file.path(adult,"default_summits",paste0("H2AK119ub_",label,".bed")))
  z$fullpeak[[name]] <- read_bed(ub(label))
}
z$universe$glK119ub <- stage(merge_bed(age$universe$GenoLate))

# 5. Whole-interval mask exclusions precede final merging. Retain
# every pre-mask and post-mask row in lexicographic chromosome order,
# needed for assigning random draws to their historical locations.
prepare <- function(study,sets) {
  rows <- list()
  masked <- sets
  for (mode in names(sets)) for (key in names(sets[[mode]])) {
    d <- sets[[mode]][[key]]
    stopifnot(!anyNA(d),all(d$end>d$start))
    use <- !hits(d,mask)
    sets[[mode]][[key]]$eligible <- use
    retained <- d[use, ..bed_key]
    if (mode=="universe") retained <- stage(merge_bed(retained))
    masked[[mode]][[key]] <- retained
    rows[[length(rows)+1L]] <- data.frame(study,mode,key,rows=nrow(d),removed=sum(!use),
         retained=nrow(retained),bp=sum(as.numeric(retained$end-retained$start)))
  }
  saveRDS(list(staged=sets,masked=masked),file.path(out,paste0(study,".rds")))
  do.call(rbind,rows)
}
summary <- rbind(prepare("S1G_candidate",age),prepare("H2AZ",z))
write_precise(summary,file.path(out,"staging.tsv"))
sources <- unique(sources)
manifest <- data.frame(path=sources,bytes=file.size(sources),
        sha256=vapply(sources,digest::digest,character(1),file=TRUE,algo="sha256"))
write_precise(manifest,file.path(out,"source_files.tsv"))
print(summary)
cat("Saved",nrow(summary),"staged and masked BED collections in",out,"\n")
