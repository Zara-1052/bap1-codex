# verification/chromatin/check_27os.R
# Compare each per-bin field and all stratum counts exactly before any
# summaries. Floating values allow 1e-12 relative + absolute for log ratios
# and calibrated sums. Require the archive's exact displayed rounding in
# every number-only audit table, including the two calibration formulas.
# Working directory: research/R
# Rscript verification/chromatin/check_27os.R

source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("27_esc/paired_alignments.R")
root <- "27_esc/tables/composition"
inputs <- "../investigations/ub_composition/esc_control/results"
audit <- "../reviews/opus_audit/code_delegates_2/results"
audit2 <- "../reviews/opus_audit/code_delegates_2/verify/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"scratch/opus/esc_control")
area <- readRDS(file.path(root,"territory.rds"))
sources <- fread(file.path(root,"peak_sets.tsv"))
fields <- c(class="lab",overlay="ovl",mask="mask")
all_bins <- aggregate <- list()
for (i in seq_len(nrow(sources))) {
  version <- sources$source[i]
  folder <- file.path(root,version)
  ref <- if (version=="nonvector") inputs else file.path(inputs,paste0("peakset_",version))
  suffix <- if (version=="nonvector") "" else paste0("_",version)
  file <- function(stem) file.path(retained,paste0(stem,suffix,".npz"))
  label_file <- file("esc_labels_50bp")
  hashes <- jsonlite::fromJSON(file.path(ref,"counts_provenance.json"))
  if (file.exists(label_file) && file.exists(file("esc_counts"))) {
    stopifnot(sha_file(label_file)==hashes$labels_sha256)
    labels <- read_npz(label_file)
    for (chr in paste0("chr",1:19)) {
      x <- readRDS(file.path(folder,"labels",paste0(chr,".rds")))
      for (role in names(fields)) {
        old <- labels[[paste0(fields[[role]],"_",chr)]]
        new <- as.integer(x[[role]])
        changes <- which(new!=as.integer(old))
        all_bins[[paste(version,chr,role)]] <- data.table(version,chr,field=role,n=length(new),
                     n_old=length(old),changed=length(changes),first=changes[1L]-1L)
      }
    }
    rm(labels)
    counts <- readRDS(file.path(folder,"counts.rds"))
    old <- read_npz(file("esc_counts"))
    stopifnot(identical(unname(dim(counts)),dim(old$counts)),all(dimnames(counts)$gsm==old$gsm))
    identifiers <- fread(file.path(folder,"count_checks.tsv"))
    stopifnot(all(identifiers$run==old$run),all(identifiers$gsm==old$gsm))
    counts_by_sample <- rbindlist(lapply(seq_along(old$gsm),function(k) {
      a <- counts[k,,,,,]
      b <- old$counts[k,,,,,]
      data.table(version,gsm=old$gsm[k],cells=length(a),differences=sum(a!=b),total=sum(a))
    }))
    aggregate[[version]] <- counts_by_sample
    for (rule in dimnames(counts)$mask) for (chr in dimnames(counts)$chrom) {
      selected <- area[source_id==version & mask==rule & chrom==chr][order(class_code,overlay)]
      before <- old$territory[match(rule,dimnames(counts)$mask),match(chr,dimnames(counts)$chrom),]
      stopifnot(all(before==selected$bp))
    }
    cat(version,"all fine labels and",length(counts),"count cells inspected\n")
  } else cat("Original per-bin and stratum files unavailable, checking saved tables only\n")
  identity <- list(label_bins_by_chrom="chrom",count_checks="gsm",
      fragment_counts_by_chrom=c("gsm","mode","mask","chrom","class_code","overlay"),
      territory_by_chrom=c("mask","chrom","class_code","overlay"))
  for (key in names(identity)) {
    name <- paste0(key,".tsv",if(grepl("fragment|territory",key)) ".gz" else "")
    compare_tables(paste0("27_",version,"_",key),file.path(folder,name),file.path(ref,name),identity[[key]])
  }
  # Keep all integer counts exact even in mixed numeric columns.
  summaries <- list(library_shares=c("gsm","mode","mask","group"),pair_effects=c("mark","pair","mode","mask","group"),
     effect_summary=c("mark","mode","mask","group"),contrasts=c("mark","pair","mode","mask","contrast"),
     cross_pairs=c("mark","wt","ko"),spike_block_se=c("mark","pair"),background_fraction="gsm",
     cerebellum_date_effects_used="date",cerebellum_mapping="scenario",spike_scale_check=c("mark","pair"))
  exact <- c("rep","n","readable","territory_bp","fly_ip","n_wt","n_ko","wt_rep","ko_rep","fly_wt","fly_ko")
  for (key in names(summaries)) {
    path <- paste0(key,".tsv")
    x <- fread(file.path(folder,path),na.strings=c("NA",""))
    y <- fread(file.path(ref,path),na.strings=c("NA",""))
    numeric <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],c(summaries[[key]],exact))
    thresholds <- switch(key,pair_effects=list(log2_rx=0,log2_share=0,log2_fly=0),
               contrasts=list(estimate=0),list())
    compare_tables(paste0("27_",version,"_",key),x,y,summaries[[key]],numeric,1e-12,1e-12,thresholds)
  }
}
if (length(all_bins)) {
  registered <- rbindlist(all_bins)
  cells <- rbindlist(aggregate)
  fwrite(registered,"verification/chromatin/27_esc_bins.tsv",sep="\t")
  fwrite(cells,"verification/chromatin/27_esc_cells.tsv",sep="\t")
  stopifnot(all(registered$n==registered$n_old),sum(registered$changed)==0L,sum(cells$differences)==0L)
  cat(sum(registered$n),"class, overlay and mask fields and",sum(cells$cells),"stratum counts exact\n")
}
old <- file.path(retained,"contrasts_before_refactor.tsv")
if (file.exists(old)) stopifnot(sha_file(old)==sha_file(file.path(inputs,"contrasts.tsv")))
checks <- file.path(root,"checks")
for (name in c("esc_recount_counts","esc_recount_contrasts","chiprx_factor_check",
               "v4_esc_rx_rebuilt","v4_esc_rx_terms","v4_esc_me3_domains")) {
  archive <- if (startsWith(name,"v4")) audit2 else audit
  original <- file.path(archive,paste0(name,".tsv"))
  fresh <- fread(file.path(checks,paste0(name,".tsv")))
  if (name=="esc_recount_counts") {
    compare_tables("27_exact_esc",fresh,original,"run")
  } else {
    format <- switch(name,esc_recount_contrasts="%.4f",chiprx_factor_check="%.8g",v4_esc_rx_rebuilt="%.6g","%.5f")
    key <- switch(name,esc_recount_contrasts=c("mark","rep"),v4_esc_rx_terms=c("mark","rep"),
       v4_esc_me3_domains="pair","gsm")
    compare_printed(paste0("27_",name),fresh,original,key,format,exact="rep")
  }
}
file <- "chiprx_input_term_effects.tsv"
header <- strsplit(readLines(file.path(audit,file),n=3L),"\t",fixed=TRUE)
fields <- c("mark","group",paste(header[[1L]][3:8],header[[2L]][3:8],sep="_"))
published <- fread(file.path(audit,file),skip=3L,header=FALSE,col.names=fields,na.strings=c("","NA"))
compare_printed("27_term_effects",fread(file.path(checks,file)),published,c("mark","group"),"%.4f")
