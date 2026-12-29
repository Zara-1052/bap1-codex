# 39_trans/section_39w1_zhao_windows.R
# Which enhancer-rich and gene-rich windows could support a trans contact?
# Unit  one published window or one 100 kb bin across twelve mouse libraries
# Inputs  37b Zhao coordinates and lab domains, 37d2 sample files, three masks and two depth controls
# Outputs  39_trans/tables/zhao/{windows.tsv,design.rds,panels.tsv,libraries.tsv}
# Working directory  research/R. Rscript 39_trans/section_39w1_zhao_windows.R

suppressPackageStartupMessages(library(GenomicRanges))
source("39_trans/maps.R")
source("32_promoters/contact_intervals.R")
out <- "39_trans/tables/zhao"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
prior <- "37_nuclear/tables"
repos <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),"mariner_hi-c")
diagnostics <- file.path(hic_root,"cooltools/mark_saddle/dev_comparison/data/replicate_validation/diagnostics")
masks <- list(cre=read_contact_bed(file.path(repos,"tads/cre_artifact_blacklist.bed")),
     merged_blacklist=read_contact_bed(file.path(repos,"abc/reference/mm10_merged_blacklist.bed")),
     encode_v2=read_contact_bed(file.path(hic_root,"mariner_hi-c/tads/mm10-blacklist.v2.bed")))
w <- function(name) {
    d <- fread(file.path(prior,paste0(name,"_loci.tsv.gz")))
    d[,.(chrom,start,end,panel=name,row=source_row,autosomal)]
}
windows <- rbind(w("enh"),w("gene"))
lab <- fread(file.path(prior,"lab_loci.tsv.gz"))[autosomal==TRUE]
samples <- fread(file.path(prior,"lab100_sources.tsv"))[,.(library=sample,file,primary=TRUE)]
extra <- data.table(library=paste0("adult_ctrl_M",2:3,"_ds_to_M1"),
          file=file.path(diagnostics,paste0("WT",2:3,"_downsampled_to_WT1.100kb.cool")),primary=FALSE)
samples <- rbind(samples,extra)

# 39w1.1  A partially masked window and a wholly excluded window differ
# Keep both, together with each of the independent exclusion flags.
for (name in names(masks)) windows[,(name):=overlaps_bed(windows,masks[[name]])]
write_precise(windows,file.path(out,"windows.tsv"))
panels <- list(enh=windows[panel=="enh"],enh_clean=windows[panel=="enh" & !cre & !merged_blacklist],
               gene=windows[panel=="gene"],gene_clean=windows[panel=="gene" & !cre & !merged_blacklist],
               lab=lab)
print(windows[,.(regions=.N,CRE=sum(cre),merged=sum(merged_blacklist),ENCODE=sum(encode_v2)),by=panel])

# 39w1.2  Form a shared 100 kb mask from twelve original libraries only
# The first audit took its weight median before removing short terminal
# bins. The independent verifier took the median after removal. Check
# each library. Neither downsampled control gets a vote in this choice.
read_map <- function(path) {
    h <- open_cooler(path)
    on.exit(h$close())
    x <- map_bins(h,100000L)
    stopifnot(!reticulate::py_to_r(h[["bins/weight"]]$attrs[["divisive_weights"]]))
    x[,full := end-start==100000L]
    valid <- x$autosome & is.finite(x$weight) & x$weight>0
    med <- median(x$weight[valid])
    med_full <- median(x$weight[valid & x$full])
    x[,own := valid & full & weight>=med/5 & weight<=med*5]
    x[,confirm := valid & full & weight>=med_full/5 & weight<=med_full*5]
    attr_value <- function(k) reticulate::py_to_r(h$attrs[[k]])
    attributes <- reticulate::py_to_r(reticulate::import_builtins(convert=FALSE)$dict(h[["bins/weight"]]$attrs))
    list(bins=x,attributes=attributes,info=data.table(total=attr_value("sum"),pixels=attr_value("nnz"),
           median_weight=med,full_median=med_full,n=sum(x$own),pass2=sum(x$confirm),
           bytes=file.info(path)$size,storage=attr_value("storage-mode")))
}
maps <- setNames(lapply(samples$file,read_map),samples$library)
b <- copy(maps[[1]]$bins[,.(bin_id,chrom,start,end,autosome,chromosome,full)])
for (map in maps) for (key in bed_keys) stopifnot(identical(map$bins[[key]],b[[key]]))
own <- sapply(maps,function(z) z$bins$own)
check <- sapply(maps,function(z) z$bins$confirm)
weights <- sapply(maps,function(z) z$bins$weight)
shared <- rowSums(own[,samples$primary])==sum(samples$primary)
second <- rowSums(check[,samples$primary])==sum(samples$primary)
stopifnot(identical(shared,second),all(b$autosome[shared]),all(b$full[shared]))
b[,common:=shared]
for (name in names(masks)) b[,(name):=overlaps_bed(b,masks[[name]])]
valid <- list(merged=b$common & !b$merged_blacklist & !b$cre,
              encode=b$common & !b$encode_v2 & !b$cre,cre_only=b$common & !b$cre)
samples <- cbind(samples,rbindlist(lapply(maps,"[[","info")))
print(samples[,.(library,n,pass2,median_weight,full_median)])
print(vapply(valid,sum,numeric(1)))
write_precise(samples,file.path(out,"libraries.tsv"))

# 39w1.3  Count covered bases only once even where two intervals touch
# A bin with half its width annotated supplies a weight of one half.
# For two windows, multiply the endpoint weights at each physical contact.
fraction <- sapply(panels,function(d) coverage_bp(b,d)/(b$end-b$start))
support <- list()
for (name in colnames(fraction)) for (mask in names(valid)) {
    eligible <- valid[[mask]] & fraction[,name]>0
    support[[length(support)+1L]] <- data.table(name,mask,touched=sum(fraction[,name]>0),
        usable=sum(eligible),chromosomes=uniqueN(b$chrom[eligible]),
        shared_enh=sum(eligible & fraction[,"enh"]>0),
        retained_bp=sum(fraction[eligible,name])*1e5,total_bp=sum(fraction[,name])*1e5)
}
print(rbindlist(support)[mask=="merged"])
write_precise(rbindlist(support),file.path(out,"panels.tsv"))
saveRDS(list(bins=b,weights=weights,valid=valid,own=own,check=check,fraction=fraction,samples=samples,
             attributes=lapply(maps,"[[","attributes")),file.path(out,"design.rds"))
cat("Saved the window and coverage definitions in",out,"\n")
