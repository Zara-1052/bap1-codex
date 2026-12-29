# Rscript verification/chromatin/check_25abd.R
# All locations, headers, library IDs, counts, masks, and discrete
# assignments must be exact. Direct ratios allow 5e-15 for divisions.
# The route limits were printed to five significant digits.
source("verification/chromatin/compare_tables.R")
source("22_ubiquitin/bin_annotations.R")
out <- "25_assays/tables"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
oa <- "../investigations/ub_composition/other_assays"
oa_res <- file.path(oa,"results")
a <- "../reviews/opus_audit/rederive_offsets_background/results"
v <- "../reviews/opus_audit/rederive_offsets_background/verify/results"
d <- "../reviews/opus_audit/code_delegates_2/results"
totals <- readRDS(file.path(out,"all_counts.rds"))
hox <- fread(file.path(out,"hox_clusters.tsv"))
territory <- fread(file.path(out,"territory.tsv"),integer64="double")
compare_tables("25a_clusters",hox,file.path(a,"territory_ubctrl_hox_clusters.tsv"),"cluster")
compare_tables("25a_hox",hox[,.(cluster=paste0("Hox",toupper(cluster)),
     ch=as.integer(sub("chr","",chrom)),start=start10,end=end10,n_genes)],file.path(oa_res,"hox_regions.tsv"),"cluster")
compare_tables("25a_territory",territory,file.path(a,"territory_ubctrl.tsv"),"chrom")
compare_tables("25a_cells",file.path(out,"cells.tsv"),file.path(d,"recount_territory.tsv"),c("class","overlay"))

# The historical review's "opus/fragments" basename now refers to a
# corrected file. Reproduce the original positive-TLEN branch here.
old <- totals[(input=="lab_bam" & version=="historical") | (input!="lab_bam" & version=="full")]
old[,source:=fcase(input=="public","astra_public",input=="lab_bam","opus_lab_bam",
                   input=="public_me3","opus_me3_realigned")]
old[,accession:=srr]
old[,path:=file.path(work,"retained",fcase(input=="public","fragments",input=="lab_bam","opus/fragments",
                 input=="public_me3","opus/fragments_me3_adult"),
                 paste0(ifelse(input=="lab_bam",name,srr),".parquet"))]
count_files <- list.files(file.path(a,"shards"),"^counts_.*tsv$",full.names=TRUE)
previous <- rbindlist(lapply(count_files,function(p)
  fread(p,na.strings=c("NA",""),colClasses=list(character="date"))))
compare_tables("25b_historical",old[,names(previous),with=FALSE],previous,"name")
full <- totals[version=="full" & assay_sample==TRUE]
restored <- full[input=="lab_bam"]
restored[,name:=library]
target <- fread(file.path(a,"hox_full_counts.tsv"))
compare_tables("25b_hox_full",restored[,names(target),with=FALSE],target,"name")
compare_tables("25b_tlen_fraction",file.path(out,"half_pair_depth.tsv"),file.path(a,"half_fragments_counts.tsv"),
               "sample",c("ratio_raw","ratio_q30","ratio_unique"),5e-15)
all_terr <- territory[chrom=="autosomes"]
for (k in c("ub","me3")) {
  check <- full[stage=="adult" & mark==k,
        c(list(library=library,run=srr,date=as.IDate(date),n_raw=n_raw,n_q30u_auto=n_unique,
               readable=readable_total,hox=hoxspan),.SD),.SDcols=class_names]
  for (name in class_names[1:7])
    check[,(paste0("t_",name)):=all_terr[[name]]/all_terr$readable_bins]
  check[,t_hox:=all_terr$hox_span_bins/all_terr$readable_bins]
  compare_tables(paste0("25b_verifier_",k),check,file.path(v,paste0("counts_",k,"_adult.tsv")),
                 "library",grep("^t_",names(check),value=TRUE),5e-15)
}

# Verify all columns carried forward to the counts and overlay studies.
# Derive historical file locations solely for the source-identity check.
files <- fread(file.path(out,"assay_counts.tsv"),na.strings="NA")
files[,path:=fcase(assay=="H2AK119ub_P12",file.path(work,"scratch/opus/other_assays/fragments",paste0(sample,".parquet")),
                  assay=="H3K27me3_adult",file.path(work,"retained/polycomb/fragments",paste0(srr,".parquet")),
                  assay=="H2AK119ub_adult_reference",file.path(work,"retained/fragments",paste0(srr,".parquet")),
                  default=file.path(work,"retained/polycomb/bam_fragments",paste0(sample,".parquet")))]
for (assay_id in c("H2AK119ub_P12","RING1B_adult","H3K27me3_P12","H3K27me3_adult")) {
  f <- paste0(assay_id,"_pairs.tsv")
  tab <- fread(file.path(oa_res,paste0("counts_",f)),colClasses=list(character="date"),na.strings=c("NA",""))
  observed <- files[route=="pairs" & assay==assay_id]
  compare_tables(paste0("25b_",assay_id),observed,tab,"sample")
}
cells <- full[,.(sample=library,assay,genotype,pair,date,n_q30=n_mapq30,n_unique,n_hox)]
cells[,path:=files[route=="pairs"]$path[match(sample,files[route=="pairs"]$sample)]]
for (name in grep("^[^_].*__",names(full),value=TRUE)) {
  if (!startsWith(name,"dup_")) cells[,(paste0("n_",name)):=full[[name]]]
}
compare_tables("25b_recount",cells,file.path(d,"recount_cells.tsv"),"sample")
target <- fread(file.path(oa_res,"class_overlay_counts.tsv"))
cells[,readable_total:=full$readable_total]
compare_tables("25b_overlay",cells[,names(target),with=FALSE],target,"sample")
# Unequal cardinality proves inequality of two unique sets. The full
# coordinate multiset for each input was also verified in 20b and 25b.
copies <- merge(restored[,.(opus=name,other=paste0(library,".parquet"),rows_other=n_raw,
           q30_other=n_mapq30,unique_other=n_unique,library)],
           old[,.(library,original=name,rows_opus=n_raw,q30_opus=n_mapq30,unique_opus=n_unique)],by="library")
copies[,opus:=original]
stopifnot(all(copies$unique_other!=copies$unique_opus))
copies[,c("identical_unique_sets","cols_opus"):=list(FALSE,"ch,left,span,mapq")]
compare_tables("25b_copies",copies[,!c("library","original")],file.path(d,"fragment_copies.tsv"),"opus")
limits <- fread(file.path(out,"filter_limits.tsv"))
sources <- c("H2AK119ubLateCtrl1","H3K27me3LateCtrl1","Ring1Bctrl1","H2AK119ubEarlyCtrl1","H3K27me3EarlyCtrl1")
t <- limits[match(sources,library)]
t[,route:=c("adult H2AK119ub (fastp + Bowtie 2.5.4)","adult H3K27me3 (fastp + Bowtie 2.5.4)",
            "RING1B (lab BAM, Bowtie 2.4.2)","P12 H2AK119ub (lab BAM, Bowtie 2.4.2)",
            "P12 H3K27me3 (lab BAM, Bowtie 2.4.2)")]
t[,frac_mapq30:=signif(frac_mapq30,5)]
compare_tables("25b_filters",t[,!c("library")],file.path(d,"route_filters.tsv"),"route")
# Independent read-1 polarity checks on the reported chromosomes.
polarity <- fread(file.path(out,"orientation.tsv.gz"))
polarity[,id:=paste0(old$name[match(library,old$library)],".parquet")]
path <- file.path(dirname(v),"logs/v_f1_halfpairs.log")
checks <- fread(path,skip="library",nrows=6L)
measured <- polarity[id %in% checks$library & chrom %in% checks$chrom,
  .(library=id,chrom,n_f66=proper,n_tlen_pos=positive,n_tlen_neg=proper-positive,n_tlen0=0L,
    pos_and_read1_forward=positive_forward,parquet_rows=positive,
    "parquet/n_f66"=round(positive/proper,4),"parquet/n_tlen_pos"=1)]
compare_tables("25b_polarity",measured,checks,c("library","chrom"))
r <- polarity[library=="Ring1Bmut4" & chrom=="chr19"]
stopifnot(r$positive==94305L,r$proper-r$positive==93751L,polarity[library=="Ring1Bmut4",sum(positive)]==3684777L)
cat("Ring1B mut4 read-1 chr19 TLEN counts and historical total exact\n")
