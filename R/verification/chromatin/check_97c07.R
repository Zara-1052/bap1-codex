source("verification/chromatin/discussion/check_display.R")

source_dir <- "../reviews/opus_audit/gst_scale/results"
x <- fresh("gst_windows")[original==TRUE]
y <- rbindlist(lapply(x$scale,function(id)
  read_source(file.path(source_dir,"deseq",paste0("deseq_summary__fall2025__",id,"__cond.tsv")))))
fields <- c("scale","n_windows","up","down","median_log2FC")
# An identical DESeq2 build, allowing 1e-12 log2 for text and reduction order.
compare_tables("97c07_windows",x[,..fields],y[,..fields],"scale","median_log2FC",atol=1e-12)
stopifnot(all(x$ctrl==7 & x$mut==7),all(x$more_gains))
a <- fresh("gst_bodies")[endpoint=="original"]
p <- a[!grepl("^2",pool),!c("endpoint","excluded")]
reference <- read_source(file.path(source_dir,"genebody_pooled_variants.tsv"))
compare_tables("97c07_pools",p,reference,c("kind","pool"),c("median","frac_negative"),atol=1e-12)
b <- a[grepl("^2",pool),.(scale=kind,batch=as.integer(pool),n_genes,
         median_log2_mut_over_ctrl=median,frac_genes_negative=frac_negative)]
r <- read_source(file.path(source_dir,"genebody_summary.tsv"))[group=="all" & batch!="all8v8"]
r[,batch:=as.integer(batch)]
compare_tables("97c07_date",b,r[,names(b),with=FALSE],c("scale","batch"),
              c("median_log2_mut_over_ctrl","frac_genes_negative"),atol=1e-12)
notes <- "The quoted range uses midpoint share at 7 and 8 pairs. RPKM at 8 pairs gives -0.123."
cells <- list(
 claim("N229","original exposures with excess of gains","six",sum(x$more_gains),-1,"gst_windows.tsv","scales",target=6),
 claim("N230","pooled track","−0.319",p[kind=="pooled_bigwig",median],3,"gst_bodies.tsv"),
 claim("N230","July and September fragment share","−0.09",p[kind=="share" & startsWith(pool,"7"),median],2,"gst_bodies.tsv",explanation=notes),
 claim("N230","all three dates fragment share","−0.11",p[kind=="share" & startsWith(pool,"8"),median],2,"gst_bodies.tsv",explanation=notes))
save_checks("97c07",do.call(rbind,cells))

