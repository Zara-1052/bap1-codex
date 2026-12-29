# 91_alignment/section_91l2b_short_fragments.R
# Did short fragments alone produce the laboratory MeCP2-GST peak count?
# Unit is one BEDPE template or one MACS2 narrow peak in S1ctrl1.
# Inputs are 91b joint mate data, F0 calls in 91l2 and 91l5 lab counts.
# Outputs in 91_alignment/tables/short include span_distribution.tsv,
# count_comparison.tsv and two RDS files with every peak and score.
# Working directory is research/R
# Rscript 91_alignment/section_91l2b_short_fragments.R

source("91_alignment/macs.R")
sample_id <- "MeCP2adult_S1ctrl1"
primary_counts <- file.path("91_alignment","tables","lab_broad.tsv")
peak_dir <- "91_alignment/tables/short"
dir.create(peak_dir,recursive=TRUE,showWarnings=FALSE)
maximum_excluded <- 120L
modes <- c("macs2","macs2q0.1")
bed <- file.path(tempdir(),"short.bedpe")

# 1. The historical F0 analysis included duplicate templates and excluded
# unplaced contigs. The span is the distance between the outer endpoints.
# Keep the category at 120 bp visible before making the strict cut.
all <- choose_templates(read_templates(sample_id),"F0")
spans <- all[,.(n=.N),by=span][order(span)]
spans[,used:=span<maximum_excluded]
print(spans[span %in% (maximum_excluded+(-2:2))])
write_precise(spans,file.path(peak_dir,"span_distribution.tsv"))
short <- all[span<maximum_excluded]
cat(nrow(short),"of",nrow(all),"fragments below",maximum_excluded,"bp\n")
write_bedpe(short,bed)
print(head(short))

# 2. Vary the narrow-peak q threshold at this fixed depth. The lab
# file has broad peaks. Matching one count would not establish matching
# boundaries. The broad re-call and overlaps are in 91l2 and 91l4.
system2(macs,"--version")
laboratory <- fread(primary_counts)
print(laboratory)
ref <- laboratory[grepl("250917_index_1_",file)]
stopifnot(nrow(ref)==1L)
result <- list()
for(mode in modes) {
    tag <- paste(sample_id,"short",mode,sep="_")
    estimate <- call_macs(bed,tag,mode)
    full_tag <- paste(sample_id,"F0",mode,sep="_")
    full <- readRDS(file.path("91_alignment/tables/recall",paste0(full_tag,".rds")))$summary
    stopifnot(estimate$fragments==nrow(short),full$fragments==nrow(all))
    result[[mode]] <- data.table(library=sample_id,mode,
        q=if(mode=="macs2") .01 else .1,limit_excluded_bp=maximum_excluded,
        available=nrow(all),retained=nrow(short),short_peaks=estimate$all_lines,
        short_primary=estimate$peaks,full_peaks=full$all_lines,
        lab_broad=ref$peaks,lab_primary=ref$primary)
}
counts <- rbindlist(result)
print(counts)
write_precise(counts,file.path(peak_dir,"count_comparison.tsv"))
cat("Saved full and restricted counts under",peak_dir,"\n")
