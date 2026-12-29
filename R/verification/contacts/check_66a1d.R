# Rscript verification/contacts/check_66a1d.R
# Compare the entire archived pilot worksheet at its reported precision.
# Counts, labels, published digits and correction identities are exact.
source("verification/contacts/compare.R")
archive <- "../investigations/noncg/records/legacy/lab_pilot.md.source"
qc <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),"mariner_hi-c/biomodal/qc-compare")
input <- "66_noncg/tables/pilot_quality"
new <- function(blob) fread(file.path(input,paste0(blob,".tsv")))
original <- readLines(archive)
copy <- readLines(file.path(qc,"wgbs_vs_emseq_comparison.md"))
# The laboratory copy and the report stored under qc-compare reflow
# the same source-file table. The measured fields precede that table.
stopifnot(identical(head(original,121L),head(copy,121L)))
panel <- function(header,fields,n) {
    first <- which(original==paste0("## ",header))
    stopifnot(length(first)==1L)
    lines <- tail(original,-first)
    lines <- head(lines,which(startsWith(lines,"---"))[1]-1L)
    data <- grep("^[|]",lines,value=TRUE)
    records <- tail(data,-2L)
    stopifnot(length(records)==n)
    entries <- lapply(records,function(s) trimws(strsplit(s,"|",fixed=TRUE)[[1]])[-1])
    rows <- as.data.table(do.call(rbind,entries))
    setnames(rows,fields)
    rows
}
numeric_text <- function(x) as.numeric(gsub("[,%x~]","",x))
convert <- function(d,names) {
    for (name in names) set(d,j=name,value=numeric_text(d[[name]]))
    d
}
wrap <- function(d) {
    d[, sample:=paste(genotype,id,sep="_")]
    d[, id:=NULL]
    d
}
keys <- c("sample","method")
earlier <- new("earlier")
corrected <- new("displayed")
tests <- list()
main <- panel("Main Comparison",c("id","genotype","method","raw_reads","q30_pct","mapping_pct",
        "duplication_pct","coverage","CpG","CH"),8)
stopifnot(all(startsWith(main$coverage,"~")== (main$method=="EM-seq")))
reference <- wrap(convert(main,names(main)[4:10]))
tests$main <- check_columns(earlier,reference,"early pilot QC labels",keys)
context <- panel("Methylation by Context",c("id","genotype","method","CpG","CHG","CHH","CH"),8)
tests$context <- check_columns(earlier,wrap(convert(context,names(context)[4:7])),
    "three contexts and combined CH",keys)
depth <- panel("Unique Aligned Read Pairs",c("id","genotype","wg","em","p_wg","p_em"),4)
depth <- wrap(convert(depth,names(depth)[3:6]))
both <- rbind(depth[,.(sample,method="WGBS",unique_pairs=wg,retained_pct=p_wg)],
              depth[,.(sample,method="EM-seq",unique_pairs=em,retained_pct=p_em)])
tests$depth <- check_columns(earlier,both,"paired yield",keys)
sizes <- panel("Insert Size",c("id","wg","em"),4)
sizes <- convert(sizes,names(sizes)[2:3])
sizes[,sample:=depth$sample[match(id,sub(".*_","",depth$sample))]]
medians <- rbind(sizes[,.(sample,method="WGBS",insert_bp=wg)],sizes[,.(sample,method="EM-seq",insert_bp=em)])
tests$earlier <- check_columns(earlier,medians,"archived insert medians",keys)
controls <- panel("EM-seq Conversion Controls",c("control","purpose",depth$sample),4)
controls <- convert(controls,depth$sample)
long <- melt(controls,id.vars="control",measure.vars=depth$sample,variable.factor=FALSE,
             variable.name="sample",value.name="nonconverted")
tests$spikes <- check_columns(new("em_spikes"),long,"control reads",c("sample","control"))

# The report's footnote specifies the full Qualimap table. Compare
# against that independent summary after identifying the clipped tail.
dir <- file.path(qc,"wgbs/multiqc/bismark/multiqc_data")
qualimap <- fread(file.path(dir,"multiqc_qualimap_bamqc_genome_results.txt"))
qualimap[,sample:=sub("^Bap1_Math1_","",Sample)]
tests$qualimap <- check_columns(corrected[method=="WGBS"],
    qualimap[,.(sample,insert_bp=median_insert_size,coverage=round(mean_coverage,2),
                 unique_pairs=mapped_paired_reads/2)],"full Qualimap summaries","sample")
size <- new("wgbs_insert_sizes")
stopifnot(all(size$full_bp==size$extended_bp),size[sample=="mut_3201",not_shown]==21514L)
conversions <- fread(file.path(dir,"multiqc_bismark_methextract.txt"))
conversions[,sample:=sub("_1_val_1$","",sub("^Bap1_Math1_","",Sample))]
converted <- rbindlist(lapply(c("CpG","CHG","CHH"),function(key) {
    data.table(sample=conversions$sample,context=key,
        modified=conversions[[paste0("meth_",tolower(key))]],
        unmethylated=conversions[[paste0("unmeth_",tolower(key))]])
}))
tests$calls <- check_columns(new("wgbs_contexts")[context!="CH"],converted,
        "alignment summary per context",c("sample","context"))

# The independent WGBS note reports Q30 by read directly. Verify these
# raw histogram numerators and the displayed rate without intermediate rounding.
second <- readLines(file.path(qc,"wgbs-qc.md"))
rows <- grep("^\\| (ctrl|mut)_.*[|] [0-9.]+M.*99[.]7%",second,value=TRUE)
stopifnot(length(rows)==4L)
id <- sub("^\\| ([^ ]+) .*","\\1",rows)
q30 <- as.numeric(sub(".*[*][*]([0-9.]+)%[*][*].*","\\1",rows))
tests$quality <- check_columns(corrected[method=="WGBS"],data.table(sample=id,q30_pct=q30),
      "single-rounding WGBS note","sample")
stopifnot(all(corrected[method=="WGBS",q20_pct]==99.7),
          all(range(corrected[method=="EM-seq",q20_pct])==c(98.9,99.1)))
# No other reported field changes. The correction affects no biological
# assignment in the subsequent pilot analysis.
changes <- list()
for (field in setdiff(names(earlier),keys)) {
    i <- which(earlier[[field]]!=corrected[[field]])
    if (length(i)) changes[[field]] <- data.table(sample=earlier$sample[i],method=earlier$method[i],field,
        before=earlier[[field]][i],after=corrected[[field]][i])
}
change <- rbindlist(changes)
stopifnot(nrow(change)==2L,all(change$method=="WGBS"),
          identical(change$sample,c("ctrl_3139","mut_3201")),
          identical(change$field,c("q30_pct","insert_bp")))
print(change)
write_precise(change,"verification/contacts/66a1d_changes.tsv")
plotted <- new("plot_values")
tests$plot <- check_columns(plotted,new("comparison"),"per-mouse data before rounding",keys)
for (tag in c("em","wgbs")) {
    hashes <- new(paste0(tag,"_sources"))
    stopifnot(all(hashes$sha256==vapply(hashes$path,function(path)digest::digest(file=path,algo="sha256"),"")))
}
write_comparisons(tests,"66a1d.tsv")
