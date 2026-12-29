# 92_provenance/section_92n1_heldout_labels.R
# How many bins depend on selecting H2AK119ub peaks in the same libraries?
# Unit  one 50 bp autosomal bin and each adult H2AK119ub library contributing to it
# Inputs  92m1 control support, 92m2 winning pair, 22a labels, 22d midpoint vectors,
#         control peaks of other marks, GENCODE vM25 genes and assembly gaps
# Outputs  92_provenance/tables/heldout/ including peak rules, per-chromosome labels,
#          every class transition and all twelve sets of fragment counts
# Working directory  research/R. Rscript 92_provenance/section_92n1_heldout_labels.R

source("92_provenance/consensus.R")
root <- "22_ubiquitin/tables"
out <- "92_provenance/tables/heldout"
ref <- "92_provenance/tables/consensus"
annotation <- "/data2/rs_256/workdir/Func_annotation_v2"
epi <- file.path(annotation,"subtracted_bedfiles/consensus/Epi")
genes_path <- "/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz"
dir.create(file.path(out,"labels"),recursive=TRUE,showWarnings=FALSE)
samples <- fread(file.path(root,"library_key.tsv"),colClasses=list(character="date"))[stage=="adult" & mark=="ub"]
observed <- readRDS(file.path(ref,"partitions/K119ub.rds"))
best <- fread(file.path(ref,"top_subsets.tsv"))[mark=="K119ub" & rank==1L]
part <- observed$part
peaks <- c(ac="K27ac",k4="K4me3",atac="ATAC",me3="K27me3")
fixed <- lapply(peaks,function(k) read_bed(file.path(epi,paste0(k,"_ctrl.bed"))))
genes <- read_gene_spans(genes_path)
gaps <- read_bed(file.path(annotation,"mm10_gaps.bed"))
dates <- sort(unique(samples$date))
cre <- fread("/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed",header=FALSE,
              col.names=c("chrom","start","end","region"))

# 92n1.1  First compare the same coverage rule before and after omission ---
# One or two controls came from each date. Leave *every* control from the
# measured date out of each corresponding reference. Including all six
# or four to five controls changes the opportunity to obtain two votes.
members <- data.table(file=colnames(part$covered))
members[,date:=format(as.Date(substr(file,1,6),format="%y%m%d"),"%Y-%m-%d")]
members[,index:=seq_len(.N),by=date]
stopifnot(setequal(members$date,dates),nrow(members)==6L)
plans <- list(all=members$file)
for (day in dates) plans[[paste0("ho_",day)]] <- members[date!=day,file]

# 92n1.2  Then hold the number of peak files fixed -----------------------
# U_A is the reconstructed union *before* any region filtering. It can
# contain extra intervals even when every laboratory interval matched.
# The two alternatives use different May controls. The first July control
# filename does not by itself resolve a unique public replicate number.
plans$U_A <- strsplit(best$libs,";",fixed=TRUE)[[1L]]
plans$U_B <- members[date %in% c("2023-09-27","2025-05-14") & index==1L,file]
plans$U_C <- members[date=="2023-09-27" | (date=="2025-05-14" & index==2L),file]
stopifnot(all(lengths(plans[c("U_A","U_B","U_C")])==2L),best$k==1L)
calls <- list(orig=observed$target)
vote <- list()
for (rule in names(plans)) {
    selected <- plans[[rule]]
    cutoff <- if (startsWith(rule,"U_")) 1L else 2L
    eligible <- rowSums(part$covered[,selected,drop=FALSE])>=cutoff
    calls[[rule]] <- merge_pieces(part,eligible)
    vote[[rule]] <- data.table(minimum=cutoff,file=selected,date=members$date[match(selected,members$file)])
}
rules <- rbindlist(vote,idcol="rule")
print(rules[rule %in% c("U_A","U_B","U_C"),.(rule,minimum,date,source=substr(file,1,24))])
write_precise(rules,file.path(out,"library_selection.tsv"))
write_precise(rbindlist(calls,idcol="rule")[chrom %in% mouse_autosomes],file.path(out,"ub_peaks.tsv.gz"))

# 92n1.3  Rebuild all eight classes with the original assignment priority -
# Readability, genes, assembly gaps and every mark except H2AK119ub stay
# fixed. Restore the original before interpreting any alternative labels.
# Each saved label vector is indexed from 1, code values run from 0 to 7.
transitions <- fragments <- list()
for (chr in mouse_autosomes) {
    original <- readRDS(file.path(root,"labels",paste0(chr,".rds")))
    n <- length(original$lab)
    common <- lapply(fixed,function(p) overlap_bins(p[chrom==chr],n))
    genic <- overlap_bins(genes[chrom==chr],n)
    assembly_gap <- overlap_bins(gaps[chrom==chr],n)
    blocked <- overlap_bins(cre[chrom==chr],n)
    grid <- vapply(calls,function(p) {
        subset <- c(common,list(ub=overlap_bins(p[chrom==chr],n)))
        control_classes(subset,genic,assembly_gap,original$rf,flank_bp=5000L)
    },integer(n))
    wrong <- which(grid[,"orig"]!=original$lab)
    if (length(wrong)) {
        i <- wrong[1L]
        print(data.table(chr,start=(i-1L)*50L,rebuilt=grid[i,"orig"],saved=original$lab[i]))
        stop("Failed to recover initial bin")
    }
    saveRDS(lapply(colnames(grid),function(key) as.raw(grid[,key])) |>
                setNames(colnames(grid)),file.path(out,"labels",paste0(chr,".rds")))
    transitions[[chr]] <- rbindlist(lapply(names(calls),function(rule) {
        key <- grid[,"orig"]*8L+grid[,rule]+64L*blocked
        bins <- tabulate(key+1L,nbins=128L)
        j <- which(bins>0L)-1L
        data.table(rule,cre=j>=64L,before=class_names[(j%%64L)%/%8L+1L],
                   after=class_names[(j%%8L)+1L],bins=bins[j+1L])
    }))

    # 92n1.4  Retain every midpoint in the occupied bin ---------------------
    # The 22d vectors count unique MAPQ-30 fragments. Each fragment
    # contributes to exactly one class under each rule. Multiple fragments
    # at a position retain their count after changing the label.
    fragments[[chr]] <- rbindlist(lapply(seq_len(nrow(samples)),function(i) {
        id <- samples$srr[i]
        mid <- readRDS(file.path(root,"midpoints",paste0(id,"_",chr,".rds")))
        stopifnot(length(mid)==n)
        present <- which(mid>0L)
        amounts <- as.numeric(mid[present])
        totals <- vapply(names(calls),function(k) {
            by_class <- rowsum(amounts,grid[present,k],reorder=FALSE)
            cells <- numeric(8L)
            cells[as.integer(rownames(by_class))+1L] <- by_class[,1]
            cells
        },numeric(8L))
        stopifnot(all(colSums(totals)==sum(amounts)))
        data.table(srr=id,rule=rep(names(calls),each=8L),class=class_names,n=as.vector(totals))
    }))
    cat(format(Sys.time()),chr,n,"bins, changed under U_A",sum(grid[,"orig"]!=grid[,"U_A"]),"\n")
    invisible(gc(FALSE))
}
movement <- rbindlist(transitions,idcol="chrom")
measurements <- rbindlist(fragments,idcol="chrom")
measurements[samples,on="srr",`:=`(public_name=i.name,date=i.date,genotype=i.genotype)]
stopifnot(!anyNA(measurements))
print(movement[,.(ub_other=sum(bins[after=="ub_other"]),changed=sum(bins[before!=after]),
                  within_cre=sum(bins[before!=after & cre])),by=rule])
write_precise(movement,file.path(out,"label_changes.tsv"))
write_precise(measurements,file.path(out,"counts_by_chrom.tsv.gz"))
cat("Saved all",nrow(measurements),"chromosome and class counts under",out,"\n")
