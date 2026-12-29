# Rscript verification/chromatin/check_24lm.R
# Require exact identities and counts. Correlations computed with
# distinct double reductions allow 1e-11 absolute. Native signal totals
# allow 1e-12 relative on large sums and the subtraction of two totals.
# Reported rounding is tested by reproducing the same displayed precision.
source("verification/chromatin/compare_tables.R")
out <- "24_scale/tables/identity"
audit <- "../reviews/opus_audit/rederive_offsets_background"
marks <- "../reviews/opus_audit/offset_marks"
a <- file.path(audit,"results")
v <- file.path(audit,"verify/results")
m <- file.path(marks,"results")
mv <- file.path(marks,"verify/results")
load_table <- function(path) fread(file.path(out,paste0(path,".tsv")),integer64="double",na.strings="NA")
assays <- c(ub="H2AK119ub",ac="H3K27ac",me3="H3K27me3")
all_kb <- list()
for (k in names(assays)) {
  all_kb[[k]] <- load_table(paste0("best_1kb_",k))
  compare_tables(paste0("24l_sqrt_",k),load_table(paste0("sqrt_",k)),
       file.path(v,paste0("identity_",assays[k],"_chr19.tsv")),c("mode","track","library"),
       c("r_sqrt","zt_cov","cov_zt"),1e-11)
  for (chr in if (k=="me3") c("chr19","chr2") else "chr19") {
    prefix <- if (k=="me3") "me3_identity_" else paste0("identity_",assays[k],"_")
    compare_tables(paste("24l_contained",k,chr,sep="_"),
       load_table(paste0("containment_",k,"_",chr)),file.path(mv,paste0(prefix,chr,".tsv")),
       c("track","library"),c("containment","containment_sparse","jaccard"),1e-12)
  }
}
best <- rbindlist(all_kb)
compare_tables("24l_best",best,file.path(a,"track_identity.tsv"),"track",c("r_best","r_second"),1e-11)
log <- readLines(file.path(audit,"logs/identity_me3.log"))
for (k in c("ac","me3")) {
  profile <- readRDS(file.path(out,paste0("one_kb_",k,".rds")))
  printed <- log[grepl(paste0("^",k,"_"),log)]
  raw <- fread(text=paste(printed,collapse="\n"),header=FALSE)
  for (kind in c("selected","residual")) {
    x <- profile[[kind]]
    y <- if (kind=="selected") head(raw,nrow(x)) else tail(raw,nrow(x))
    setnames(y,c("track",colnames(x)))
    compare_tables(paste("24l",kind,k,sep="_"),data.table(track=rownames(x),round(x,3)),y,"track")
  }
}
zoom <- load_table("five_kb")
for (chr in c("chr17","chr18","chr19")) for (mode in c("all","genotype")) {
  if (chr=="chr17" && mode=="all") next
  x <- zoom[scope==mode & chrom==chr & method=="zoom",!c("method","scope","chrom")]
  file <- paste0("me3_numbering",if (chr=="chr19" && mode=="all") "" else paste0("_",chr),
                 if (mode=="genotype") "_withingenotype" else "",".tsv")
  compare_tables(paste("24l_zoom",chr,mode,sep="_"),x,file.path(m,file),"track",c("r_best","r_second"),1e-11)
}
z <- dcast(zoom,scope+chrom+track~method,value.var=c("best_public","r_best"))
z[,r_change:=r_best_fixed-r_best_zoom]
z[,changed:=best_public_zoom!=best_public_fixed]
print(z[,.(changed=sum(changed),max_change=max(abs(r_change))),by=.(chrom,scope)])
fwrite(z,"verification/chromatin/24l_zoom_change.tsv",sep="\t")

d <- load_table("native_totals")[mark!="atac"]
annotation <- fread(file.path(a,"track_totals_annotated.tsv"))
num <- c("total_readable","total_all","total_unreadable","frac_unreadable")
# The original collector reread the numeric shard records with pandas.
# Three numbers changed by one binary digit. Keep the shard test exact
# and replay only the collector's decimal import on the new values.
source("shared/formats.R")
pd <- reticulate::import("pandas",convert=FALSE)
io <- reticulate::import("io",convert=FALSE)
builtins <- reticulate::import_builtins(convert=FALSE)
display <- vapply(d$p99_nonzero_readable,function(x)reticulate::py_to_r(builtins$repr(x)),"")
numbers <- paste(c("height",display),collapse="\n")
reentered <- as.numeric(reticulate::py_to_r(pd$read_csv(io$StringIO(numbers))$height$to_numpy()))
decimal <- d[,.(key,original=p99_nonzero_readable,readback=reentered)]
decimal[,change:=readback-original]
print(decimal[change!=0])
source("shared/precision.R")
write_precise(decimal,"verification/chromatin/24m_serialization.tsv")
collected <- d[,names(annotation),with=FALSE]
collected[,p99_nonzero_readable:=reentered]
compare_tables("24m_annotated",collected,annotation,"key",num,rtol=1e-12)
shards <- rbindlist(lapply(list.files(file.path(a,"shards"),"^track_totals_",full.names=TRUE),fread))
keys <- c("mark","cond","rep")
compare_tables("24m_shards",d[,names(shards),with=FALSE],shards,keys,num,rtol=1e-12)
by_mask <- fread(file.path(a,"lab_binset_totals.tsv"))
compare_tables("24m_lab_bins",d[,names(by_mask),with=FALSE],by_mask,keys,
               setdiff(names(by_mask),keys),rtol=1e-12)
compare_tables("24m_mask",d[mark %in% c("ac","ub"),.(set_id=paste0("adult_",mark),track,
         condition=cond,batch=date,T_opus_label=exact_readable_total,T_nonN25)],
         file.path(m,"mask_sensitivity.tsv"),"track",c("T_opus_label","T_nonN25"),rtol=1e-12)
for (k in names(assays)) {
  x <- d[mark==k,.(mark=unname(assays[k]),track=basename(path),exact_readable_total,
              emu32_total,emu64_total,n_intervals,n_offgrid_ends=nonaligned_ends,opus_readable_total=emu32_total,
              opus_over_exact=precision_ratio,emu32_over_opus=1,emu64_over_exact=emu64_total/exact_readable_total)]
  compare_tables(paste0("24m_totals_",k),x,file.path(v,paste0("totals_",assays[k],".tsv")),"track",
                 c("exact_readable_total","emu64_total","opus_over_exact","emu64_over_exact"),rtol=1e-12)
  x <- d[mark==k,.(track=basename(path),path,genotype=cond,batch=date_by_number,
                   batch_alt=if(k=="me3")date_by_identity else NA_character_,T_nonN,T_opusbins64=exact_readable_total,
                   T_all,nonzero_bins,T_opus_f32=emu32_total,p99_all,nbins_all)]
  compare_tables(paste0("24m_assays_",k),x,file.path(mv,paste0("totals_adult_",k,".tsv")),
                 "track",c("T_nonN","T_opusbins64","T_all"),rtol=1e-12)
}
annotation <- d[,.(mark=unname(assays[mark]),track=basename(path),geno=ifelse(cond=="ctrl","Ctrl","Mut"),
                   public_by_identity=library,date_by_identity,date_by_number,exact=exact_readable_total,opus32=emu32_total)]
compare_tables("24m_verifier_tracks",annotation,file.path(v,"track_totals_annotated.tsv"),"track","exact",rtol=1e-12)
z <- load_table("scale_estimates")[mark!="atac"]
compare_tables("24m_offsets",z[dating=="date_by_identity" & total %in% c("total_readable","total_all"),
                               !c("dating")],file.path(a,"offsets.tsv"),c("mark","total","unit"),
               c("offset_geometric","offset_arithmetic"),1e-11)
ver <- z[unit!="pooled" & total %in% c("exact_readable_total","emu32_total"),
         .(mark=unname(assays[mark]),dating,totals=ifelse(total=="emu32_total","opus32","exact"),
           date=ifelse(unit=="mean_of_dates","mean",unit),offset=offset_arithmetic)]
compare_tables("24m_verifier",ver,file.path(v,"offsets_verifier.tsv"),
               c("mark","dating","totals","date"),"offset",1e-11)
variants <- dcast(z[dating=="date_by_identity" & total %in%
               c("total_readable","auto_all","autoX_all","autoX_minus_mask")],
               total+mark~unit,value.var="offset_arithmetic")
setnames(variants,c("total","mean_of_dates"),c("variant","mean"))
compare_tables("24m_variants",variants,file.path(a,"offset_variants.tsv"),c("variant","mark"),
               names(variants)[-(1:2)],atol=.00005)
# Original float diagnostic printed six significant digits and six
# decimal places for the ratio. Recover pre-multiplication float32
# values directly from the native profile to test those displays.
source("shared/measurements.R")
active <- readRDS("22_ubiquitin/tables/labels/chr1.rds")$lab<7L
np <- reticulate::import("numpy",convert=FALSE)
accumulate <- reticulate::py_get_attr(np$add,"accumulate")
lines <- readLines(file.path(audit,"logs/float32_check.log"))
# Read the tab-delimited field labels independently of whitespace layout.
old <- fread(text=paste(gsub("[[:space:]]+"," ",lines[grepl("^H3",lines)]),collapse="\n"),header=FALSE)
old <- old[,.(track=V1,s32=V3,s64=V5,ratio=V7)]
ac <- d[mark=="ac"]
sums <- rbindlist(lapply(seq_len(nrow(ac)),function(i) {
  x <- read_track("chr1",ac$track[i],Sys.getenv("BAP1_BINS","02_chromatin_signals/bins"))[active]
  s32 <- tail(as.numeric(reticulate::py_to_r(accumulate(np$asarray(x,dtype="float32")))),1L)
  data.table(track=basename(ac$path[i]),s32=signif(s32,6),s64=signif(sum(x),6),ratio=round(s32/sum(x),6))
}))
compare_tables("24m_float32",sums,old,"track")
