# 66_noncg/section_66a1c_pilot_EM.R
# How were the pilot EM-seq coverage and context estimates calculated?
# Unit  one adult mouse, assessed at raw, mapped, deduplicated and called stages
# Inputs  66a1 pilot identities and EC2 fastp, flagstat, Picard, nonconverted
#         read counts and MethylDackel per-cycle tallies
# Outputs  66_noncg/tables/pilot_quality/em_{reads,contexts,spikes,sources}.tsv
# Working directory  research/R
# Rscript 66_noncg/section_66a1c_pilot_EM.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
repos <- Sys.getenv("REPOS","/data2/codex/repos")
root <- file.path(repos,"mariner_hi-c/biomodal/qc-compare/emseq")
out <- "66_noncg/tables/pilot_quality"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
lookup <- fread("66_noncg/tables/pilot_qc.tsv")
samples <- fread("01_measurements/tables/wgbs_samples.tsv")$sample_id
chromosomes <- c(paste0("chr",1:19),"chrX","chrY")
controls <- c("phage_lambda","plasmid_puc19c","phage_T4","phage_Xp12")
assumed_read_bp <- 100L
assumed_genome_bp <- 2.73e9
stopifnot(!anyDuplicated(lookup$library),setequal(samples,lookup$sample_id))

# 66a1c.1  Separate quality-passing reads from quality-failing reads --------
# The original summary uses the first flagstat column for % mapped
# and estimated depth. Picard reports duplicate pairs separately from
# unpaired reads. Its percentage gives each read one vote.
read_totals <- function(lines,category) {
    pattern <- paste0("^[0-9]+ [+] [0-9]+ ",category,"( [(].*)?$")
    record <- grep(pattern,lines,value=TRUE)
    if (length(record)!=1L) {print(record);stop("Expected one flagstat category ",category)}
    fields <- strsplit(record," ",fixed=TRUE)[[1L]]
    setNames(as.numeric(fields[c(1,3)]),c("pass","fail"))
}
picard_row <- function(path,header) {
    lines <- readLines(path)
    row <- which(startsWith(lines,paste0(header,"\t")))
    stopifnot(length(row)==1L)
    fread(text=paste(lines[row+0:1],collapse="\n"),sep="\t",header=TRUE)
}
records <- methyl <- spikes <- paths <- list()
for (id in samples) {
    code <- lookup[sample_id==id,library]
    files <- c(fastp=file.path(root,"fastp",paste0(code,".fastp.json")),
        flags=file.path(root,"stats/flagstats",paste0(code,".flagstat")),
        picard=file.path(root,"stats/markdups",paste0(code,".markdups_log")),
        inserts=file.path(root,"stats/insert_size",paste0(code,".insertsize_metrics")),
        nonconverted=file.path(root,"stats/nonconverted_counts",paste0(code,".nonconverted_counts.for_agg.tsv")),
        bias=file.path(root,"methylDackelExtracts/mbias",paste0(code,".combined_mbias.tsv")))
    paths[[id]] <- files
    fastp <- jsonlite::fromJSON(files["fastp"])$summary
    raw <- fastp$before_filtering
    filtered <- fastp$after_filtering
    stopifnot(raw$total_reads==filtered$total_reads,raw$total_reads*101==raw$total_bases,
              abs(filtered$q30_bases/filtered$total_bases-filtered$q30_rate)<1e-6)
    flags <- readLines(files["flags"])
    primary <- read_totals(flags,"primary")
    mapped <- read_totals(flags,"primary mapped")
    duplicate <- read_totals(flags,"primary duplicates")
    picard <- picard_row(files["picard"],"LIBRARY")
    left <- picard$READ_PAIRS_EXAMINED-picard$READ_PAIR_DUPLICATES
    examined <- 2*picard$READ_PAIRS_EXAMINED+picard$UNPAIRED_READS_EXAMINED
    duplicated <- 2*picard$READ_PAIR_DUPLICATES+picard$UNPAIRED_READ_DUPLICATES
    stopifnot(picard$LIBRARY==code,examined==sum(mapped),duplicated==sum(duplicate),
              abs(duplicated/examined-picard$PERCENT_DUPLICATION)<=5.01e-7)
    size <- picard_row(files["inserts"],"MEDIAN_INSERT_SIZE")
    stopifnot(size$PAIR_ORIENTATION=="FR")
    # No EM-seq genome-wide coverage tool was used in this comparison.
    # Keep the explicitly assumed read length separate from raw read size.
    observed <- mapped["pass"] - duplicate["pass"]
    depth <- observed * assumed_read_bp / assumed_genome_bp
    records[[id]] <- data.table(sample=id,method="EM-seq",raw_reads=raw$total_reads,raw_pairs=raw$total_reads/2,
        bases_before=raw$total_bases,bases_after=filtered$total_bases,
        q20_pct=100*filtered$q20_bases/filtered$total_bases,q30_pct=100*filtered$q30_bases/filtered$total_bases,
        primary=primary["pass"],failed_primary=primary["fail"],mapped=mapped["pass"],failed_mapped=mapped["fail"],
        duplicates=duplicate["pass"],failed_duplicates=duplicate["fail"],
        examined_pairs=picard$READ_PAIRS_EXAMINED,duplicate_pairs=picard$READ_PAIR_DUPLICATES,
        unique_pairs=left,mapping_pct=100*mapped["pass"]/primary["pass"],
        duplication_pct=100*duplicated/examined,retained_pct=100*left/(raw$total_reads/2),
        coverage=depth,coverage_with_failed=(sum(mapped)-sum(duplicate))*assumed_read_bp/assumed_genome_bp,
        full_bp=size$MEDIAN_INSERT_SIZE)

    # 66a1c.2  Pool all read positions on autosomes and sex chromosomes --
    # 66a1 reported autosomes separately. This earlier note adds X and Y,
    # and excludes mitochondrial and spike-in controls. CH is a ratio of
    # summed counts, so the two contexts receive different weights.
    bias <- fread(files["bias"])
    stopifnot(all(chromosomes %in% bias$chr),setequal(unique(bias$Position),1:101))
    keep <- bias[chr %in% chromosomes]
    tab <- keep[,.(modified=sum(nMethylated),unmethylated=sum(nUnmethylated)),by=context]
    stopifnot(setequal(tab$context,c("CpG","CHG","CHH")))
    tab <- rbind(tab,tab[context!="CpG",.(context="CH",modified=sum(modified),unmethylated=sum(unmethylated))])
    tab[,pct:=100*modified/(modified+unmethylated)]
    methyl[[id]] <- cbind(data.table(sample=id,method="EM-seq"),tab)

    # 66a1c.3  These are filtered read counts, not percentages -------------
    flagged <- fread(files["nonconverted"],header=FALSE,col.names=c("library","control","nonconverted"))
    flags <- flagged[control %in% controls]
    stopifnot(all(flags$library==code),nrow(flags)==length(controls),setequal(flags$control,controls))
    spikes[[id]] <- cbind(data.table(sample=id),flags)
}
reads <- rbindlist(records)
chemistry <- rbindlist(methyl)
diagnostic <- rbindlist(spikes)
print(reads[,.(sample,raw_reads,q30_pct,mapping_pct,duplication_pct,unique_pairs,coverage)])
print(chemistry[context=="CH"])
print(dcast(diagnostic,sample~control,value.var="nonconverted"))
write_precise(reads,file.path(out,"em_reads.tsv"))
write_precise(chemistry,file.path(out,"em_contexts.tsv"))
write_precise(diagnostic,file.path(out,"em_spikes.tsv"))
paths <- sort(unique(unname(unlist(paths))),method="radix")
write_precise(data.table(path=paths,sha256=vapply(paths,function(p)digest::digest(file=p,algo="sha256"),"")),
              file.path(out,"em_sources.tsv"))
cat("Saved all four pilot EM-seq comparison records in",out,"\n")
