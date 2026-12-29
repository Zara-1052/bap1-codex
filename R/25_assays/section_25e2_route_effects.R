# 25_assays/section_25e2_route_effects.R
# What part of an early H3K27me3 difference could read processing explain?
# Unit: a comparison of the same two million submission spots per library.
# Inputs: 25e1 lab measurements and positions. If BAP1_ME3_RUN contains
# realignments from reprocess_me3.R use those BAMs. Otherwise begin the
# public route at the earliest surviving per-library summary.
# Outputs: tables/routes/ route shares, effects, identity evidence when
# present, and explicit input provenance for each library.
# Working directory: research/R
# Rscript 25_assays/section_25e2_route_effects.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("20_fragments/mate_table.R")
source("22_ubiquitin/bin_annotations.R")
source("25_assays/spot_pairs.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
out <- file.path(assay_root,"routes")
realignment <- Sys.getenv("BAP1_ME3_RUN")
supplied <- "../reviews/opus_audit/code_delegates_2/results/route_parity_shares.tsv"
mm10 <- fread(file.path(work,"reference_data/mm10.fa.fai"),header=FALSE)
names_early <- c("H3K27me3EarlyCtrl1","H3K27me3EarlyMut1")
meta <- fread("20_fragments/tables/local_bams.tsv")[match(names_early,sample)]
scales <- c("lab_trimmomatic_bt2.4.2","realigned_fastp_bt2.5.4")
fields <- c(class_names[1:7],"quiet","ov_up","ov_down","hox")
masks <- lapply(mouse_autosomes,function(chr)
  readRDS(file.path(assay_root,"masks",paste0(chr,".rds"))))
regions <- fread("25_assays/tables/hox_clusters.tsv")
n <- 2000000L

# 25e2.1  Align spot IDs if both BAMs can be decoded ----
# The original public first-2M FASTQs and their unsorted BAM were removed.
# A different 2M-spot subsample drawn across each file is not equivalent.
sources <- ident <- measurements <- list()
for (i in 1:2) {
  name <- names_early[i]
  srr <- meta$run[i]
  lab <- fread(file.path(out,paste0(name,"_lab_shares.tsv")))
  path <- file.path(realignment,srr,"aligned.bam")
  if (nzchar(realignment) && file.exists(path)) {
    result <- read_spots(path,srr,n,mm10)
    a <- result$positions
    b <- readRDS(file.path(out,paste0(name,"_positions.rds")))
    common <- merge(a,b,by="index",suffixes=c("_public","_lab"))
    same <- common$chrom_public==common$chrom_lab
    gap <- abs(common$pos_public-common$pos_lab)
    ident[[name]] <- data.table(library=name,realigned_read1_q30=nrow(a),lab_read1_q30=nrow(b),
      common=nrow(common),same_position=sum(same & gap==0L),frac_same=mean(same & gap==0L),
      same_chrom_within_200bp=sum(same & gap<=200L),frac_within_200bp=mean(same & gap<=200L))
    public <- cbind(library=name,route=scales[2],spot_shares(result$fragments,regions,masks))
    origin <- "fresh_alignment"
  } else {
    public <- fread(supplied)[library==name & route==scales[2]]
    stopifnot(nrow(public)==1L)
    # A supplied six-significant-digit share represents a whole count
    # divided by the recorded depth. Require exactly one admissible count
    # in each rounding interval before computing full-precision effects.
    printed <- as.numeric(public[,..fields])
    count <- round(printed*public$readable)
    same_display <- function(count) signif(count/public$readable,6)==printed
    stopifnot(all(same_display(count)),!any(same_display(count-1) | same_display(count+1)),
              sum(count[1:7])==public$readable,count[8]==sum(count[1:2]))
    for (j in seq_along(fields)) public[,(fields[j]):=count[j]/readable]
    origin <- if (workbook_start) "supplied_realigner_shares_original_start" else "supplied_realigner_shares"
    # The original FASTQs and two-million-spot alignments are absent.
    # The two overlay columns cannot be assigned corrected coordinates
    # from a share alone. Preserve them only in the as-read calculation.
    if (workbook_start) public[,c("ov_up","ov_down"):=list(NA_real_,NA_real_)]
  }
  sources[[name]] <- data.table(library=name,lab="fresh_BAM_subset",public=origin,
                                paired_spot_check=name %in% names(ident))
  measurements[[name]] <- rbind(lab,public,use.names=TRUE)
}
provenance <- rbindlist(sources)
print(provenance)
fwrite(provenance,file.path(out,"inputs.tsv"),sep="\t")
if (length(ident)>0L) write_precise(rbindlist(ident),file.path(out,"identity.tsv"))

# 25e2.2  Change only the read-processing route within a genotype contrast ----
# Aggregate class and Hox shares retain different units, but the two
# genotype contrasts have the same log2 scale. The route effect is public
# minus laboratory processing for this one early control–mutant pair.
shares <- rbindlist(measurements)
effects <- data.table(class=fields)
for (route_name in scales) {
  x <- shares[route==route_name][match(names_early,library)]
  effects[,(route_name):=log2(as.numeric(x[2,..fields])/as.numeric(x[1,..fields]))]
}
delta <- effects[class=="me3_only",..scales]-effects[class=="quiet",..scales]
effects <- rbind(effects,cbind(class="me3_only_minus_quiet",delta),use.names=TRUE)
effects[,realigned_minus_lab:=get(scales[2])-get(scales[1])]
per_library <- shares[,as.list(log2(as.numeric(.SD[route==scales[2],..fields])/
                                    as.numeric(.SD[route==scales[1],..fields]))),by=library]
setnames(per_library,names(per_library)[-1L],fields)
print(effects)
write_precise(shares,file.path(out,"route_parity_shares.tsv"))
write_precise(effects,file.path(out,"route_parity_effects.tsv"))
write_precise(per_library,file.path(out,"within_library.tsv"))
cat("Saved processing comparison in",out,"\n")
