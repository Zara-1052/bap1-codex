# Integrate all per-map checks. Reproduce the small diagnostics from
# Opus and establish which laboratory and software versions remain.
source("verification/contacts/trans_checks.R")
directory <- "verification/contacts"
matches <- list()
summary <- list()
for (name in samples$id) {
    previous <- file.path(outside,"results/fithic")
    b <- readRDS(file.path(out,"prepared",paste0(name,".rds")))$bins[autosome==TRUE]
    b[, `:=`(nan_weight=!finite,bias_normalized=fifelse(finite,
                raw_bias_written/mean(raw_bias_written[finite]),NA_real_))]
    b[, in_bounds := finite & between(bias_normalized,.5,2)]
    matches[[name]] <- check_columns(b,fread(file.path(previous,paste0("bias_",name,".tsv.gz")),na.strings=c("","NA")),
                       paste(name,"normalized bias"),c("chrom","start"),exact=c("raw_bias_written"),relative=1e-12)
    raw <- fread(file.path(out,"raw_fit",paste0(name,"_tests.tsv.gz")))
    old <- fread(file.path(out,"normalized",paste0(name,"_candidates.tsv.gz")))
    after <- fread(file.path(out,"normalized",paste0(name,"_summary.tsv.gz")))
    counts <- fread(file.path(out,"raw_fit",paste0(name,"_counts.tsv.gz")))
    p <- counts[which(p_file>0),abs(p-p_file)/p_file]
    q <- old[which(q_file>0 & q_file<.05),abs(q_asrun_re-q_file)/q_file]
    part <- raw[,.(inter_pairs,inter_sum,nan_weight_bins=sum(b$nan_weight),
            bins_in_bounds_as_written=sum(b$old_bias>0),bins_in_bounds_normalized=sum(b$in_bounds),
            p_rederive_compared=counts[which(p_file>0),sum(multiplicity)],
            `p_rederive_reldev_gt_1e-5`=sum(p>1e-5),p_rederive_max_reldev=max(p),
            anchor_pairs_observed=nrow(old),`anchor_sig_file_q<1e-3`=sum(old$anchor_call),
            `anchor_sig_asrun_re_q<1e-3`=sum(old$q_asrun_re<.001,na.rm=TRUE),
            q_re_vs_file_max_rel_dev_sig=max(q),
            `genome_sig_asrun_q<1e-3`=audit_001,`genome_sig_asrun_q<0.05`=audit_05)]
    summary[[name]] <- cbind(part,after)
    stable <- fread(file.path(directory,paste0("39matchedrank_",name,".tsv")))
    original <- fread(file.path(directory,paste0("39rawfile_",name,".tsv")))
    stopifnot(stable$failures==0L,all(original$decisions==0L),sum(original$rows)>0,
              sum(original$trans_calls)==raw$original,
              sum(original$cis_calls)==raw$audit_001-raw$original)
}
merged <- rbindlist(summary)
prior <- fread(file.path(outside,"results/fithic_summary_all.tsv"))
exact <- setdiff(names(prior),c("p_rederive_max_reldev","q_re_vs_file_max_rel_dev_sig"))
matches$summary <- check_columns(merged,prior,"historical totals",c("tp","cond"),exact=exact,tolerance=1e-14)

# Cross-check archived checksums without altering the originals.
manifest <- readLines(file.path(outside,"results/MD5SUMS.txt"))
files <- sub("^[0-9a-f]+ +","",manifest)
hash <- sub(" .*","",manifest)
current <- as.character(tools::md5sum(file.path(outside,files)))
record <- data.table(files,hash,current,matched=hash==current)
stopifnot(all(record$matched))
write_precise(record,file.path(directory,"39outside_manifest.tsv"))
artifacts <- c("F7_anchors.source.py.txt","F7_circos.source.py.txt","F7_refit.source.py.txt")
versions <- fread(file.path(directory,"39_revision_sources.tsv"))
stopifnot(all(artifacts %in% versions[archived==TRUE,copy]))
old_dates <- readLines(file.path(outside,"verify/logs/v9_input_mtimes.log"))
paths <- unique(sub(".*0000 /","/",grep("^[0-9]{4}-",old_dates,value=TRUE)))
dates <- data.table(path=paths,when=as.character(file.info(paths)$mtime),exists=file.exists(paths))
dates[, compared:=sub("[.].*$","",old_dates[match(path,sub(".*0000 /","/",old_dates))])]
dates[, newer := when>compared]
write_precise(dates,file.path(directory,"39outside_dates.tsv"))

# Independently ask hictk to list the two merged-file normalizations
# checked in the original header verification.
tool <- file.path(Sys.getenv("HICTK_PREFIX","/home/ubuntu/miniconda3/envs/hictk"),"bin/hictk")
normalization <- readLines(file.path(outside,"verify/logs/v7_hictk_normalizations.log"))
for (i in c(1L,3L)) {
    file <- sub("^== ","",normalization[i])
    result <- system2(tool,c("dump","-t","normalizations",file),stdout=TRUE)
    print(data.table(file,normalizations=result))
    stopifnot(identical(result,normalization[i+1L]))
}

# Verify plot quantities independently against the staged, full-rank
# laboratory heat maps, including both the symmetric clipping limits.
f <- file.path(out,"saddle")
cell <- fread(file.path(f,"map_plot.tsv.gz"))
for (band in c("longcis","shortcis")) {
    suffix <- if (band=="longcis") "" else "_shortcis"
    archive <- read_npz(file.path(hic_root,"cooltools/mark_saddle/blacklist_masked/adult",
                                     paste0("saddle_matrices_25kb",suffix,".npz")))
    stem <- paste0("K27me3_",band,"_fixedctrl__")
    ctrl <- log2(archive[[paste0(stem,"ctrl")]][2:41,2:41])
    mut <- log2(archive[[paste0(stem,"mut")]][2:41,2:41])
    for (panel in c("ctrl","mut","delta")) {
        ref <- switch(panel,ctrl=ctrl,mut=mut,delta=mut-ctrl)
        d <- cell[regime==band & map==panel]
        y <- ref[cbind(d$row,d$column)]
        bound <- if (panel!="delta") .4 else if (band=="longcis") .1 else .2
        key <- paste(band,panel)
        matches[[key]] <- check_columns(d,data.table(score=y,color=pmin(1,pmax(-1,y/bound)),
                                                      limit=bound),key,tolerance=1e-9)
    }
}
selection <- fread(file.path(f,"score_plot.tsv"))
for (stage in c("adult","P13")) {
    for (suffix in c("_corner10","_shortcis")) {
        file <- file.path(hic_root,"cooltools/mark_saddle/blacklist_masked",stage,
                          paste0("self_association_scores_25kb",suffix,".csv"))
        y <- fread(file)
        tag <- paste(stage,suffix)
        bands <- unique(y$regime)
        x <- selection[timepoint==stage & regime %in% bands]
        matches[[tag]] <- check_columns(x,y,tag,c("mark","regime","partition"),tolerance=1e-10)
    }
}
write_comparisons(matches,"39trans_release.tsv")
