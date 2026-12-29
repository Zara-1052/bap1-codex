# Rscript verification/rna/check_64_processing.R after 64r–s4 from research/R
source("verification/rna/atac_checks.R")
checks <- list()
logs <- function(file,v=FALSE) trimws(readLines(file.path(study64,if (v) "verify/logs" else "logs",paste0(file,".log"))))
final <- logs("final_checks")
lines <- function(x,y,name) compare_sheet(data.frame(line=x),data.frame(line=y),name)
folder <- "64_atac/regional"
x <- read64("cre_windows.tsv",folder)
x$median_fold <- round(x$median_fold,3L)
checks$cre <- compare_sheet(x,read64("cre_windows.tsv",audit64),"Cre calls",atol=0,rtol=0)
d <- read64("cre_membership.tsv.gz",folder)
checks$dropped <- compare_sheet(data.frame(removed=d$cre,kept=!d$cre),
                         data.frame(removed=d$removed,kept=d$retained),"Cre file memberships",atol=0,rtol=0)
z <- read64("cre_comparison.tsv",folder)
summit <- subset(z,run=="summit" & window %in% x$window)
s <- logs("small_checks")
a <- read64("artifact_difference.tsv",folder)
checks$extra <- lines(sprintf("%s 4K/4L rows %d default_summits rows %d only in 4K/4L %d of which in Cre windows %d ; only in default_summits %d",
                       a$direction,a$plot,a$default,a$only_plot,a$in_cre,a$only_default),
                    grep("4K/4L",s,value=TRUE),"extra BED coordinates")
checks$summit <- lines(sprintf("summit run %s windows %d up %d down %d",summit$window,summit$peaks,summit$up,summit$down),
                 grep("^summit run",s,value=TRUE),"summit and Cre")
b <- subset(z,run=="full" & !window %in% x$window)
checks$windows <- lines(sort(sprintf("E. %s:%.0f-%.0f Mb peaks %d, up %d, down %d",b$chr,b$start/1e6,b$end/1e6,b$peaks,b$up,b$down)),
           sort(grep("^E[.]",final,value=TRUE)),"background and outlier calls")
medians <- ifelse(is.na(b$median_fold),"nan",sprintf("%.3f",b$median_fold))
checks$inline <- lines(sort(sprintf("%s %d %d peaks %d up %d down %d median Fold %s",b$chr,b$start,b$end,b$peaks,b$up,b$down,medians)),
             sort(grep("^chr",logs("chr14_chr7_calls"),value=TRUE)),"first background medians")
x <- read64("index_components.tsv")
expected <- read.delim(file.path(study64,"logs/idxstats.log"),skip=1L,header=FALSE,col.names=names(x))
x$share <- round(x$share,4)
checks$index <- compare_sheet(x,expected,"all BAM index fields",atol=0,rtol=0)
a <- read64("adapter.tsv")
records <- vapply(c("raw","trimmed"),function(name) {
  d <- a[a$stage==name,]
  sprintf("C. %s ctrl1 R1 Nextera adapter %%, last position %s: %.4f; max %.4f",
   name,tail(d$position,1),tail(d$nextera_pct,1),max(d$nextera_pct))
},character(1))
checks$adapter <- lines(records,grep("^C[.]",final,value=TRUE),"Nextera percentages")
p <- read64("processing.tsv")
m <- read64("macs_support.tsv")
t <- read64("peak_files.tsv")
f <- substr(t$peaks_file[t$xls_present],1,40)
reference <- paste0("B. MACS2 all-fragment peaks.xls: (library, minimum pileup, 1st percentile pileup): [",
    paste(sprintf("('%s', %d, %.1f)",f,m$pileup_min,m$pileup_p01),collapse=", "),"]")
checks$pileup <- lines(reference,grep("^B[.]",final,value=TRUE),"MACS2 abundance")
lengths <- read64("fragment_modes.tsv")
values <- apply(lengths[grep("^span",names(lengths))],1L,paste,collapse=", ")
checks$modes <- lines(sprintf("D. %s fragment counts at 36..48 bp: [%s]",lengths$library,values),
             grep("^D[.]",final,value=TRUE),"local fragment spans")
checks$spans <- lines(sprintf("%s spans 36..48: [%s]",lengths$library,values),
             grep("^ATAC",logs("span_hist"),value=TRUE),"earlier local inspection")
checks$improper <- lines(paste0("F. non-proper share of MAPQ>=15 reads per library: {",
      paste(sprintf("'%s': %s",p$library,round(p$nonproper_q15,4)),collapse=", "),"}"),
           grep("^F[.] non-proper",final,value=TRUE),"non-proper read fractions")
c <- read64("concentrations.tsv")[1:2,]
checks$calibration <- lines(c(sprintf("F. log2(AM/GM library size) = %.4f",c$shift[1]),
    sprintf("F. %s: median(my - lab) conc ctrl %.4f, mut %.4f",c$region,c$ctrl,c$mutant)),
    grep("^F[.] (log2|fullpeak|summit)",final,value=TRUE),"calibration offset")
for (i in 1:2) {
  log <- logs(paste0("de_",c$region[i]))
  row <- grep("^calibration Pearson",log,value=TRUE)
  corr <- as.numeric(strsplit(row," +")[[1]][c(5,7,12,19)])
  current <- unlist(c[i,c("r_ctrl","r_mut","r_difference","r_model")],use.names=FALSE)
  if (anyNA(corr)) {
    print(strsplit(row," +")[[1]])
    stop("Cannot parse original calibration")
  }
  checks[[c$region[i]]] <- compare_sheet(data.frame(r=signif(current,7)),
           data.frame(r=corr),paste("concentration correlations",c$region[i]),atol=0,rtol=0)
}
plot <- read64("plot_candidates.tsv")
checks$plots <- lines(sort(plot$file),sort(grep("^/",logs("v11_plot_search",TRUE),value=TRUE)),"plot search")
found <- read64("near_rows.tsv")
checks$rows <- lines(paste(found$lines,found$file),grep("^[0-9]+ /",logs("v16_peaklist_search",TRUE),value=TRUE),
                     "file length search")
beds <- read64("atac_beds.tsv")
checks$beds <- lines(sort(paste(beds$lines,beds$file)),
          sort(grep("^[0-9]+ .*/atac_seq/",logs("v18_peaks_parent",TRUE),value=TRUE)),"candidate BED sizes")
copies <- read64("report_copies.tsv")
stopifnot(length(unique(copies$md5))==1L,startsWith(copies$md5[1],"3387b113"),nrow(copies)==2L)
installed <- read64("diffbind_effective_sizes.tsv")
checks$installed <- compare_sheet(installed["installed"],data.frame(installed=installed$arithmetic),
                                 "DiffBind installed library sizes",atol=0,rtol=0)
extract <- function(log) {
  first <- grep("^== dba.count",log)[1L]
  last <- grep("^DiffBind version:",log)[1L]
  x <- log[first:last]
  x[!grepl("^<bytecode:",x)]
}
checks$namespace <- lines(extract(trimws(readLines("logs/rna/64s2.2.log"))),extract(logs("v15_diffbind_source",TRUE)),
                           "installed DiffBind code and settings")
write_checks(do.call(rbind,checks),"verification/rna/64_processing.tsv")
