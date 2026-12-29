# 66_noncg/section_66a0_raw_CH.R
# How far upstream do the two CH measurement records go on this machine?
# Unit  one raw CHG/CHH source file and one gene aggregate per library
# Inputs  original laboratory job logs, eight deep aggregate pairs and
#         optional NONCG_RAW_DIR with the actual recorded source files
# Outputs  66_noncg/tables/{raw_CH_sources,deep_source_summary}.tsv,
#          and raw/* only when the specified upstream files exist
# Working directory  research/R. Rscript 66_noncg/section_66a0_raw_CH.R

suppressPackageStartupMessages({ library(data.table); library(Rsamtools) })
source("66_noncg/raw_CH.R")
source("shared/precision.R")
setDTthreads(1L)
repos <- Sys.getenv("REPOS","/data2/codex/repos")
em <- file.path(repos,"emseq-repo")
pilot <- file.path(repos,"mariner_hi-c/biomodal/non_cg_analysis/bigwigs/logs")
out <- "66_noncg/tables"
dir.create(out,recursive = TRUE,showWarnings = FALSE)
raw <- Sys.getenv("NONCG_RAW_DIR",file.path(em,"methylDackelExtracts"))
reference <- Sys.getenv("NONCG_RAW_REFERENCE",file.path(raw,"mm10+controls.fa"))
bed <- fread(file.path(em,"data/gene_bodies.protein_coding.bed"),header = FALSE,
       col.names = c("chrom","start","end","gene_name","gene_id","strand","gene_type","gene_length"))

# 66a0.1  Identify both source files for each recorded library
# The deep and pilot EM collections have different identifiers and dates.
# Their downstream summaries cannot be interchanged.
deep <- lapply(Sys.glob(file.path(em,"logs/ca_filter/*.out")),function(path) {
    lines <- readLines(path)
    name <- sub(" \\.\\.\\.$","",sub("^Processing ","",grep("^Processing ",lines,value = TRUE)))
    id <- sub(".*adult_((ctrl|mut)_[MF][12])_.*","\\1",name)
    total <- gsub(",","",grep("^  Total sites:",lines,value = TRUE))
    data.table(sample = id,method = "deep",source = name,log = path,
              n_ch = as.numeric(sub(".*Total sites: ([0-9]+).*","\\1",total)),
              n_ca = as.numeric(sub(".*CA sites: ([0-9]+).*","\\1",total)))
})
pilot_logs <- c(Sys.glob(file.path(pilot,"emseq_noncg_to_bedgraph_*out")),
                Sys.glob(file.path(pilot,"wgbs_noncg_to_bedgraph_*out")))
pilot_sources <- lapply(pilot_logs,function(path) {
    lines <- readLines(path)
    id <- sub("Sample: +","",grep("^Sample:",lines,value = TRUE)[1L])
    method <- sub("_.*","",basename(path))
    file <- basename(sub("^CH[GH]: +","",grep("^CH[GH]:",lines,value = TRUE)))
    data.table(sample = id,method,source = file,log = path)
})
inputs <- rbindlist(c(deep,pilot_sources),fill = TRUE)
inputs[, available := file.exists(file.path(raw,source))]
stopifnot(!anyDuplicated(inputs$source),all(inputs[,.N,by = .(sample,method)]$N == 2L))
print(inputs[,.N,by = .(method,available)])
write_precise(inputs,file.path(out,"raw_CH_sources.tsv"))

# 66a0.2  Rebuild the gene and lambda summaries at the earliest retained step
# Summing sites across genes counts a site twice at overlapping genes.
# The total is therefore an overlap-pair count in the earlier log.
summaries <- list()
for (id in sort(unique(inputs[method == "deep",sample]))) for (context in c("CH","CA")) {
    base <- file.path(em,"results",if (context == "CA") "ca" else "","02_aggregate/aggregated")
    data <- fread(file.path(base,paste0(id,"_genebody_mch.tsv")))
    control <- fread(file.path(base,paste0(id,"_lambda.tsv")))
    stopifnot(identical(data$gene_id,bed$gene_id),control$sample_id == id)
    count <- if (context == "CH") inputs[sample == id,sum(n_ch)] else inputs[sample == id,sum(n_ca)]
    measured <- data[n_ch_sites > 0]
    summaries[[paste(id,context)]] <- data.table(sample = id,context,total_from_filter = count,
          n_gene = nrow(data),n_observed = nrow(measured),
          overlaps = sum(data$n_ch_sites),median_sites = median(measured$n_ch_sites),
          median_coverage = median(measured$total_coverage),body_rate = sum(data$meth_reads)/sum(data$total_coverage),
          lambda_sites = control$lambda_n_sites,lambda_coverage = control$lambda_total_cov,
          lambda_rate = control$lambda_meth_reads/control$lambda_total_cov)
}
print(rbindlist(summaries))
write_precise(rbindlist(summaries),file.path(out,"deep_source_summary.tsv"))

# 66a0.3  The optional full raw route needs both actual files per sample
# and the indexed control reference for the deep data. No table is read
# as a stand-in for calls. On EC2 the job logs and aggregates remain.
supplied <- inputs[,.(available = all(available)),by = .(sample,method)]
for (row in which(supplied$available)) {
    id <- supplied$sample[row]
    assay <- supplied$method[row]
    files <- file.path(raw,inputs[method == assay & sample == id,source])
    destination <- file.path("66_noncg/raw",assay,id)
    dir.create(destination,recursive = TRUE,showWarnings = FALSE)
    if (assay == "deep") {
        stopifnot(file.exists(reference),file.exists(paste0(reference,".fai")))
        aggregated <- aggregate_deep(files,reference,bed)
        saveRDS(aggregated,file.path(destination,"CH_CA.rds"))
    } else {
        for (ch in paste0("chr",c(1:19,"X","Y","M"))) {
            rates <- pilot_bedgraph(files,assay,ch)
            write_precise(rates,file.path(destination,paste0(ch,".tsv.gz")))
        }
    }
}
if (!any(supplied$available)) message("No raw input pairs available. Per-read filters and site-to-gene aggregation remain unverified.")
cat("Saved the available gene-body and external-control information under",out,"\n")
