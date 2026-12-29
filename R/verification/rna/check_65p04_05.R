# From research/R   Rscript verification/rna/check_65p04_05.R
source("verification/rna/meth_panel_checks.R")
source("65_methylation_panels/chromatin_context.R")
checks <- exact <- list()
# Rerun the three original R exports and compare all retained copies
# including every column of the nine earlier handoff tables.
reference <- "../reviews/audit_methylation/results/portable_correction"
hash <- function(path) {
  h <- if (endsWith(path,".gz")) gzfile(path,"rb") else file(path,"rb")
  on.exit(close(h))
  bytes <- readBin(h,"raw",n=1e8)
  stopifnot(length(bytes)<1e8)
  digest::digest(bytes,algo="sha256",serialize=FALSE)
}
duplicates <- list()
for (dir in c("handoff","states")) {
  folder <- file.path(replay5,dir)
  latest <- if (dir=="handoff") reference else issued5
  for (file in list.files(folder)) {
    other <- file.path(latest,file)
    if (!file.exists(other)) other <- sub("\\.gz$","",other)
    if (!file.exists(other)) next
    duplicates[[file]] <- data.frame(source=other,rerun=hash(file.path(folder,file)),reference=hash(other))
  }
}
copies <- do.call(rbind,duplicates)
write_precise(copies,file.path(proof5,"65p_source_hashes.tsv"))
print(table(copies$rerun==copies$reference))
stopifnot(all(copies$rerun==copies$reference),nrow(copies)==15L)
tss <- read_panel_file("knownGene_starts.rds")
for (which in names(tss)) checks[[which]] <- compare_sheet(tss[[which]],
  read4(paste0(which,"_tss.bed.gz"),file.path(replay5,"tss")),paste(which,"starts"))
d <- read_panel_file("dmr_states.rds")
for (name in names(d)) {
  file <- paste0(name,if(startsWith(name,"gene")) "_states_labconv.tsv.gz" else "_states.tsv.gz")
  ref <- read4(file,file.path(replay5,"states"))
  checks[[name]] <- compare_sheet(d[[name]][names(ref)],ref,file,
    hits="dmr_qvalue",signed=c("mod_difference","dmr_qvalue","dmr_pvalue","mod_fold_change"))
  checks[[paste(name,"q")]] <- compare_sheet(d[[name]][c("dmr_qvalue","dmr_pvalue")],
    ref[c("dmr_qvalue","dmr_pvalue")],paste(file,"tails"),
    atol=0,rtol=1e-8,hits="dmr_qvalue",signed=c("dmr_qvalue","dmr_pvalue"))
}
# Original exposure tables were Python's independent calculation.
# It sorted by q then took the first call for each symbol.
v <- read_npz(file.path(capture5,"verification.npz"))
for (unit in c("gene","promoter")) {
  ref <- read4(paste0(unit,"_states_reimplemented.tsv"),second5)
  full <- d[[if (unit=="gene") "gene_mc" else "prom_mc"]]
  x <- full[!full$duplicate,]
  key <- if (unit=="gene") "gene" else c("chr","start","end")
  names(x)[match(c("chromatin_state","dmr_qvalue","mod_difference","significant","H3K27me3"),names(x))] <-
    c("state","q","diff","sig","K27me3")
  checks[[paste0(unit," independently")]] <- compare_sheet(x[names(ref)],ref,paste(unit,"q-sorted states"),key,
    signed="diff",hits="q")
  if(unit=="gene") x <- x[match(ref$gene,x$gene),]
  prefix <- if(unit=="gene") "g" else "p"
  exact[[paste0(prefix,"dist")]] <- part4(paste(unit,"gap"),x$distance_to_tss,v[[paste0(prefix,"dist")]])
  for (flag in c("K27me3","K27ac","K4me3","K4me1","Biv")) {
    label <- paste0(prefix,"ov_",flag)
    field <- switch(flag,K27me3="K27me3",Biv="Bivalent",paste0("H3",flag))
    exact[[label]] <- part4(label,x[[field]],v[[label]])
  }
}
gst <- read_panel_file("gst_states.rds")
old <- read4("gst_peaks_states.tsv.gz",issued5)
checks$gst <- compare_sheet(gst[names(old)],old,"peak labels",hits="FDR",signed=c("Fold","FDR"))
ref <- read4("gst_peak_states_reimplemented.tsv.gz",second5)
z <- transform(gst,seqnames=chr,state=chromatin_state,cls=ifelse(mecp2_class=="Not Significant","NS",
                      sub("MeCP2 ","",mecp2_class)))
checks$v_gst <- compare_sheet(z[names(ref)],ref,"independent GST",hits="FDR",signed=c("Fold","FDR"))
checks$rates <- check5("p3_gst_peaks_per_state",read5("peak_state_rates"),"chromatin_state")
exact$gap <- part4("GST distance",gst$dist_to_tss,v$gst_dist)
exact$pc2 <- part4("start + 1",gst$shifted_state %in% polycomb,v$pc2)
for (flag in c("K27me3","K27ac","K4me3","K4me1","Biv")) {
  field <- if (flag=="Biv") "Bivalent" else paste0("H3",flag)
  label <- paste0("gst_ov_",flag)
  exact[[label]] <- part4(label,gst[[field]],v[[label]])
  shifted <- ordered_overlaps(transform(gst[c("chr","start","end")],start=start+1L),read_chip(field))
  exact[[paste0(label,"2")]] <- part4(paste(label,"shifted"),shifted>0,v[[paste0("gov2_",flag)]])
}
arrays5(exact,"04_05_membership")
finish5(checks,"04_05")
