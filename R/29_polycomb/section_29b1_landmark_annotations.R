# 29_polycomb/section_29b1_landmark_annotations.R
# Which assay and reference populations meet at each summit or gene start?
# Unit    a valid adult H2AK119ub, H3K27ac or ATAC summit, or a vM25 transcription start
# Inputs  03a peak, gene and PC1 tables, 29a2, 29c04, 34c RNA, 41c public calls, lab consensus BEDs
# Outputs 29_polycomb/tables/landmarks/*_anchor.rds with mapping and exclusion summaries
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29b1_landmark_annotations.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
source("shared/decimal_input.R")
out <- "29_polycomb/tables/landmarks"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
tables <- "03_regions/tables"
files <- anchor_paths()
masks <- readRDS("29_coding/tables/masks.rds")
rna <- as.data.table(readRDS("34_regional/tables/rna25_coverage_ordered.rds"))
external <- as.data.table(readRDS("41_development/tables/public_calls.rds"))
old <- fread("29_polycomb/tables/legacy/original_me3_ac.tsv.gz")[clean==TRUE]
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
previous <- c(file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2/mm10_gaps.bed"),
              file.path(work,"retained/contacts/rna25.parquet"),
              file.path(work,"retained/development/public_calls.parquet"))
assays <- c("ub","ac","atac","genes")
peaks <- c("ub","ac","me3","atac")
consensus <- c("normal_ac","normal_me3","P60_ac","P60_me3","epi_ac","epi_me3","epi_ac_mut",
               "epi_me3_mut","P12_ac","P12_me3")
age_profiles <- c("ac_P7","ac_P60","dhs_P7","dhs_P14","dhs_P60","zic_P7","zic_P60","me3_P7",
                  "me3_P14","me3_P60","me3_wt","me3_kdm6b","me3_div1","me3_div7")
rna_fields <- c("cov_count","cov_mean","cov_change","cov_logfold",
                "near_100_mean","near_100_change","near_500_mean","near_500_change")
references <- data.table(path=previous,sha256=fingerprint(previous),size=file.size(previous))
write_precise(references,file.path(out,"additional_inputs.tsv"))

# 29b1.1  Restore historical decimal precision at the file boundaries ----
# The earlier DiffBind import used a particular decimal decoder twice,
# first on raw output and then on an intermediate text table. Apply it
# only to those five fields. The 03a selections and source rows stand.
paths <- fread(file.path(tables,"region_sources.tsv"))[grepl("diffbind_results",path),path]
names(paths) <- c("ub","atac","me3","ac","ring")
peak_fields <- c("Conc","Conc_mut","Conc_ctrl","Fold","FDR")
load_peaks <- function(label) {
  d <- fread(file.path(tables,paste0(label,".tsv.gz")))
  prior <- tsv_decimal(unname(paths[label]),c("Peak_Chr","Peak_Start","Peak_End",peak_fields))
  i <- d$source_row
  stopifnot(all(prior$Peak_Chr[i]==d$chrom),all(prior$Peak_Start[i]-1L==d$start),all(prior$Peak_End[i]==d$end))
  historical <- reparse_decimal(prior[i,peak_fields])
  stopifnot(all(sign(d$Fold)==sign(historical$Fold)),all((d$FDR<.05)==(historical$FDR<.05)))
  d[,(peak_fields):=historical]
  d
}
assay_data <- setNames(lapply(peaks,load_peaks),peaks)
assay_data$genes <- m25()
# The 29a2 result originally went through a ten-significant-digit export.
written <- data.frame(Fold=sprintf("%.10g",old$Fold),FDR=sprintf("%.10g",old$FDR))
old[,c("Fold","FDR"):=reparse_decimal(written)]
references <- lapply(files[consensus],read_intervals)
pc_bins <- function(age) {
  x <- fread(file.path(tables,paste0(age,"_pc1.tsv.gz")))
  x[,wt:=(ctrl_M1+ctrl_M2+ctrl_M3)/3]
  x[,mutant:=(mut_M1+mut_M2+mut_M3)/3]
  x[,delta:=mutant-wt]
  fields <- c("wt","mutant","delta")
  x[,(fields):=reparse_decimal(x[,..fields])]
  x[clean==TRUE]
}
compartments <- list(adult=pc_bins("adult"),P13=pc_bins("P13"))
stopifnot(!anyDuplicated(rna,by=c("chrom","start")),!anyDuplicated(external,by=c("assay","row")))

# 29b1.2  Choose a landmark without moving its full interval ----
# A valid summit is necessary for a peak. For genes use the first
# transcribed base, including on the minus strand. Keep original
# zero-based row keys even after exclusions. Five autosomes were held
# outside the training panel before fitting, screening and ranking.
positions <- function(label) {
  d <- copy(assay_data[[label]])
  d[,row:=.I-1L]
  if (label=="genes") d[,center:=tss] else d <- d[valid_summit==TRUE]
  d[,c("assay","held","landmark"):=list(label,chrom %in% heldout,paste0(label,"_",row))]
  d[,clear4k:=clear_of_masks(centered_region(d,2000L),masks)]
  d[,eligible:=clean & clear4k]
  setcolorder(d,"row")
  d
}
ub <- positions("ub")
print(ub[,.(n=.N,eligible=sum(eligible)),by=held])
print(head(ub[eligible==FALSE,.(landmark,chrom,center,clean,clear4k)]))

# 29b1.3  Interrogate a one-base point at every analysis location ----
# Presence in a control consensus and overlap with a differential
# peak answer different questions. Keep either possibility visible.
annotate_points <- function(d) {
  p <- centered_region(d,0L)
  for (k in consensus) d[,(k):=touching(p,references[[k]])>0L]
  for (mark in peaks) for (sign in c("gain","loss")) {
    selected <- assay_data[[mark]][clean & direction==sign]
    d[,(paste0(mark,"_",sign)):=touching(p,selected)>0L]
  }
  pairs <- matches(p,old)
  if (anyDuplicated(pairs$i)) stop("More than one historical interval at ",d$landmark[pairs$i[anyDuplicated(pairs$i)]])
  for (field in c("Fold","FDR","width")) {
    value <- rep(NA_real_,nrow(d))
    value[pairs$i] <- old[[field]][pairs$j]
    d[,(paste0("historic_",field)):=value]
  }
  d
}

# 29b1.4  Keep a missing contextual measurement separate from zero ----
# All sites in a 25 kb interval share RNA and compartment values.
# A developmental overlap is a count of replicates with at least
# one direct peak. Sites with no valid mm10-to-mm9 mapping
# retain missing values.
annotate_context <- function(d,label) {
  b <- d[,.(chrom,start=(center%/%25000L)*25000L)]
  for (stage in names(compartments)) {
    x <- compartments[[stage]]
    stopifnot(!anyDuplicated(x,by=c("chrom","start")))
    nearest <- x[b,on=c("chrom","start")]
    prefix <- if (stage=="adult") "pc_" else "e_pc_"
    d[,(paste0(prefix,c("c","m","d"))):=nearest[,.(wt,mutant,delta)]]
  }
  broad <- rna[b,on=c("chrom","start")]
  d[,(paste0("rna_",rna_fields)):=broad[,rna_fields,with=FALSE]]
  public <- external[assay==label]
  hit <- public[match(d$row,row)]
  mapped <- !is.na(hit$chrom)
  stopifnot(all(d$center[mapped]==hit$center[mapped]),all(d$chrom[mapped]==hit$chrom[mapped]))
  for (name in age_profiles) {
    replicates <- grep(paste0("^",name,"_r[0-9]+$"),names(hit),value=TRUE)
    stopifnot(length(replicates) %in% c(2L,3L))
    k <- rowSums(as.matrix(hit[,..replicates])>0,na.rm=TRUE)
    k[!mapped] <- NA_real_
    d[,(paste0("ext_",name)):=k]
  }
  d
}
summary <- list()
for (label in assays) {
  d <- positions(label)
  d <- annotate_points(d)
  d <- annotate_context(d,label)
  stopifnot(!anyDuplicated(d$landmark),!anyDuplicated(d$row))
  summary[[label]] <- d[,.(n=.N,eligible=sum(eligible),miss_pc=sum(is.na(pc_c)),
       miss_rna=sum(is.na(rna_cov_mean)),mapped=sum(!is.na(ext_ac_P60)),
       in_original=sum(!is.na(historic_Fold))),by=.(assay,held)]
  print(summary[[label]])
  saveRDS(d,file.path(out,paste0(label,"_anchor.rds")))
}
write_precise(rbindlist(summary),file.path(out,"anchor_summary.tsv"))
cat("Saved landmark annotations in",out,"\n")
