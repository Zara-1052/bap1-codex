# Rscript verification/contacts/check_92q24.R
# Use exact counts, coordinates, ranks and displayed precision. A native
# BigWig sum is checked separately from the interval integration.
source("verification/contacts/compare.R")
p <- "92_provenance/tables/markers"
ref <- "../reviews/opus_audit/provenance"
log <- function(name) readLines(file.path(ref,"logs",paste0(name,".log")))
value <- function(name) fread(file.path(p,paste0(name,".tsv")))
r <- function(x,n=2) as.numeric(sprintf(paste0("%.",n,"f"),x))
g <- function(x,n=4) as.numeric(sprintf(paste0("%.",n,"g"),x))
checks <- list()
x <- value("igg_files")
old <- c(log("igg_md5"),log("oldctrl_md5"))
files <- data.table(path=sub("^[a-z0-9]+ +","",old),md5=sub(" .*","",old))
checks$md5 <- check_columns(x[path %in% files$path],files,"copied tracks",keys="path")
checks$truncated <- check_columns(x[!opens==TRUE,.(bytes,opens)],
                   data.table(bytes=425984L,opens=FALSE),"truncated track")
summary <- value("igg_summary")
ids <- paste0("earlier_IgG_aligned_reads_",c("ctrl","mut"))
headers <- data.table(id=ids,n_chroms=66L,autosomes=19L,n_intervals=c(9408666,7133991),min=0,
       max=c(17950,11998),median=1,distinct=c(241L,192L),first_values=paste(0:11,collapse=","),
       version=4,nLevels=6,nBasesCovered=2730871774,minVal=0,maxVal=c(17950,11998),
       sumData=c(1429571589,953236454),sumSquared=c(421703877607,189111635310))
checks$header <- check_columns(summary,headers,"BigWig headers and first values",keys="id")
by_chr <- value("igg_chromosomes")
counts <- by_chr[,.(n=sum(n_intervals),covered=sum(positive),sum=signif(sum(signal),6),
              X="chrX" %in% chrom,Y="chrY" %in% chrom,M="chrM" %in% chrom),by=id]
checks$intervals <- check_columns(counts,data.table(id=ids,n=c(9408666,7133991),covered=c(613645875,472740070),
           sum=c(1.42957e9,9.53236e8),X=TRUE,Y=TRUE,M=TRUE),"integrated chromosomes",keys="id")
hist <- rbindlist(lapply(list.files(file.path(p,"genome"),"_lengths[.]tsv$",full.names=TRUE),fread))
hist <- hist[,.(n=sum(n)),by=.(id,span)][order(id,span)][,head(.SD,10),by=id]
expected <- data.table(id=rep(ids,each=10),span=c(6,7,11,14,35,49,50,95,100,121,6,21,49,50,61,95,100,114,140,150),
          n=c(1,1,1,1,1,1,16266,1,6430,1,1,1,1,13833,1,1,6210,1,1,5042))
checks$spans <- check_columns(hist,expected,"first thousand runs per chromosome",keys=c("id","span"))
stats <- value("track_totals")
a <- stats[id %in% ids,.(id,autosomal=g(autosomal,6),chrX=r(chrX_over_auto,5),chrY=r(chrY_over_auto,6),
                         chrM=r(chrM_over_auto,6))]
checks$chroms <- check_columns(a,data.table(id=ids,autosomal=c(1.3443e9,8.95783e8),
       chrX=c(.05455,.05560),chrY=c(.003707,.003729),chrM=c(.002172,.001698)),"IgG chromosomes",keys="id")
windows <- value("igg_regions")
a <- windows[,.(id,region,region_sum,fraction=g(fraction,4),relative_density=r(relative_density,3))]
expected <- data.table(id=rep(ids,each=3),region=rep(c("Atoh1_locus","Math1cre_insertion_site","Bap1_region_100kb"),2),
           region_sum=c(34450,121450,90550,25100,74400,63600),fraction=c(2.563e-5,9.034e-5,6.736e-5,2.802e-5,8.306e-5,7.1e-5),
           relative_density=c(7.173,1.207,1.594,7.762,1.073,1.627))
checks$local <- check_columns(a,expected,"IgG regions",keys=c("id","region"))
x <- value("sex_screen")
b <- fread(text=paste(log("sex_check")[-(1:2)],collapse="\n"),header=FALSE,col.names=c("file","short","X"))
checks$sex <- check_columns(x[,.(file,short=r(short_Y_per_million),X=r(chrX_over_auto,4))],b,
                                "short Y calibration",keys="file")
a <- value("bin_tests")
stopifnot(all(a$integrated==a$exact))
checks$probes <- check_columns(a[,.(n=.N,maximum=max(abs(integrated-exact)),total=sum(integrated)),by=chrom],
        data.table(chrom=c("chr6","chr19"),n=c(28,20),maximum=0,total=c(34450,1500)),"native sums",keys="chrom")
at <- value("atoh1_reference")
checks$rank <- check_columns(at,data.table(start=c(64733500,64734000,64734500),rank=c(79L,42L,252L)),
                             "SUZ12 position ranks",keys="start")
b <- fread(text=paste(log("atoh1_genomewide_rank")[-(1:3)],collapse="\n"))
x <- value("atoh1_rank")
x[,track:=paste0(sub("^[^_]+_","",id),".bw")]
for (col in c("atoh1_enrich","SUZ12top500_median_enrich","SUZ12top500_p95","SUZ12top500_max")) set(x,j=col,value=r(x[[col]]))
x[,atoh1_vs_top500_median:=r(atoh1_vs_top500_median,1)]
checks$enrichment <- check_columns(x,b,"genome-wide ranks and enrichment",keys="track")
lines <- readLines(file.path(ref,"verify/logs/v1_igg_bap1.log"))
rows <- grep("^(IgG_|plotted_H2AK119ub[^ ]+\t)",lines,value=TRUE)
b <- fread(text=paste(sub("\tautosomal_total=.*","",rows),collapse="\n"),header=FALSE,
            col.names=c("track","deleted_sum","flank_sum","density_ratio"))
x <- value("igg_bap1")
checks$signal <- check_columns(x[,.(track,deleted_sum=r(deleted_sum,1),flank_sum=r(flank_sum,1),
                      density_ratio=r(density_ratio,3))],b,"IgG and ubiquitin density",keys="track")
x <- value("igg_pair_equivalents")
checks$equivalent <- check_columns(x[,.(track,signal_per_pair=r(signal_per_pair,0),deleted=r(deleted,1),flank=r(flank,1))],
      data.table(track=c("IgG_ctrl","IgG_mut"),signal_per_pair=180,deleted=c(15.1,25.1),flank=c(12.5,16.9)),
      "pair equivalents",keys="track")
x <- value("igg_tail")
checks$tail <- check_columns(x[,.(trials,deleted,observed=r(observed,3),baseline=r(baseline,3),expected=r(expected,3),
               probability=g(probability,3),ub_ratio=r(ub_ratio,3),igg_ratio=r(igg_ratio,3))],
         data.table(trials=42,deleted=25,observed=.595,baseline=.547,expected=.216,probability=1.09e-7,ub_ratio=.228,igg_ratio=1.231),
         "conditional tail")
write_comparisons(checks,"92q24.tsv")
