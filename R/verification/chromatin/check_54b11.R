source("verification/chromatin/compare_printed.R")
source("shared/precision.R")
study <- "../reviews/strand_biology"
tables <- "54_biochemical_review/tables"
checks <- "verification/chromatin/fields"
read_tsv <- function(path, name, classes=NA) {
  f <- file.path(path,name)
  as.data.table(read.delim(f,check.names=FALSE,na.strings=c("NA",""),colClasses=classes))
}
prior <- function(name,...) read_tsv(study,name,...)
fresh <- function(name,...) read_tsv(tables,name,...)

reference <- file.path("verification/chromatin/54b_reference",Sys.getenv("BAP1_BIOCHECK","second"))
replayed <- function(name,...) read_tsv(reference,name,...)
historical_log <- function(name) readLines(file.path(study,name))

# Panel A of Patiño-Parrado Figure 5, counts and classification order from
# the visible panel legend. Require every deduced clone class to agree.
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
copies <- file.path(work,"scratch/strand_biology")
source_files <- fresh("panel_files.tsv")
stopifnot(nrow(source_files)==10L)
counts <- data.table(ploidy=c("2C","4C"),n=c(30L,78L),asymmetric=c(2L,12L),
                     both=c(15L,31L),neither=c(13L,35L))
x <- fresh("peg3_counts.tsv")
compare_tables("54b11_panel_A",x[,names(counts),with=FALSE],counts,"ploidy")
markers <- fresh("peg3_markers.tsv")
stopifnot(identical(markers$color,rep(rep(c("green","blue","red"),2),c(13,2,15,35,12,31))))
# Repeat with neighboring pixel columns and brightness cutoffs.
ppm <- tempfile(fileext=".ppm")
stopifnot(system2("djpeg",c("-pnm","-outfile",shQuote(ppm),shQuote(file.path(copies,"peg.jpg"))))==0L)
stream <- file(ppm,"rb")
stopifnot(identical(readLines(stream,n=3L),c("P6","796 903","255")))
pixels <- array(as.integer(readBin(stream,"raw",n=796L*903L*3L)),c(3,796,903))
close(stream)
sensitivity <- list()
for (panel in counts$ploidy) {
  m <- markers[ploidy==panel]
  yr <- if (panel=="2C") 186:504 else 54:885
  for (offset in -1:1) for (cutoff in c(175,185,195)) {
    x <- unique(m$x)+offset
    inside <- apply(pixels[,x,yr],2,max)<cutoff
    spans <- rle(inside)
    end <- cumsum(spans$lengths)
    middle <- yr[floor(end[spans$values]-(spans$lengths[spans$values]-1)/2)]
    colors <- c("red","green","blue")[apply(pixels[,x,middle],2,which.max)]
    stopifnot(identical(colors,m$color))
    sensitivity[[length(sensitivity)+1L]] <- data.table(ploidy=panel,x,cutoff,rows=length(middle),
        asymmetric=sum(colors=="blue"),delta_rows=sum(colors!=m$color))
  }
}
write_precise(rbindlist(sensitivity),file.path(checks,"54b11_color_checks.tsv"))
print(counts)
cat("18 column/threshold readings agreed on every row.\n")

# The direct counts in Dukatz Table S1 supply the same estimates at every
# matched width. Gao Figure S9 values .83 and .91 were read visually.
published <- fresh("reaction_counts.tsv")
flank <- prior("balanced/flank_qc.tsv")
compare_tables("54b11_reaction",published[,.(file,published_C,published_reads)],
      unique(flank[,.(file,published_C,published_reads)]),"file")
stopifnot(all(round(published$published_C/published$published_reads,3)==published$displayed_fraction))
spacing <- fresh("spacing.tsv")
stopifnot(identical(spacing$intervening,2:15),
          identical(spacing$plus_C_offset,4:17),identical(spacing[review_example==TRUE,plus_C_offset],c(11L,14L)))
# Ravichandran Fig. 6A endpoint check against a separate manual reading of
# the image. Ranks 17–246 are not labeled in that panel.
shown <- data.table(rank=c(1:16,247:256),hexamer=strsplit(paste(
  "CACGTC GACGTC CACGTG GACGTG CACGAG TACGTC GACGAG GACGAT TACGTG CACGGT GACGGT CACGTA",
  "GACGTA CCCGTC GCCGTG CACGAC TGCGCA ATCGCC TTCGCA TTCGCC TTCGCT AGCGCA GGCGCC GGCGCG CGCGCG ATCGCG"),
  " ")[[1]],slope=-c(1.83,1.80,1.76,1.75,1.75,1.74,1.73,1.71,1.67,1.66,1.65,1.63,
                     1.61,1.60,1.59,1.59,.23,.22,.21,.21,.21,.20,.18,.17,.02,.01))
actual <- read_tsv("54_enzyme_controls/tables","displayed_endpoints.tsv")[column=="non_CGI_84",
       .(rank,hexamer=observed,slope=round(rate,2))]
compare_tables("54b11_endpoints",actual,shown,"rank")

# The truncation is intentional. Check the original 64 KiB prefix and
# every complete decoded line against GSM1643932 in the full release.
d <- fresh("gabel_rates.tsv")
probe <- fresh("gabel_probe.tsv")
full <- file.path(work,"downloads/direction",d[gsm=="GSM1643932",name])
prefix <- file.path(copies,"gse67292.txt.gz")
stopifnot(identical(readBin(full,"raw",n=65536L),readBin(prefix,"raw",n=65536L)))
part <- tempfile()
warn <- tempfile()
stopifnot(system2("gzip",c("-dc",shQuote(prefix)),stdout=part,stderr=warn)==1L)
con <- gzfile(full,"rt")
decoded <- readLines(part,warn=FALSE)
stopifnot(identical(readLines(con,n=sum(probe$rows)),head(decoded,-1)),
          startsWith(readLines(con,n=1L),tail(decoded,1L)))
close(con)
workbook <- read_tsv("56_gabel/tables","workbook_rates.tsv")[gsm %in% d$gsm]
compare_tables("54b11_workbook",d[,.(gsm,sample,row,CG)],workbook[,.(gsm,sample,row,CG=proportion)],"gsm")
probe_rates <- read_tsv("56_gabel/tables","placement_checks.tsv")[gsm %in% d$gsm]
compare_tables("54b11_full_counts",d[,.(gsm,CG)],probe_rates[,.(gsm,CG=round(rate,6))],"gsm")
beard <- fresh("beard_libraries.tsv")
beard_words <- fresh("beard_motifs.tsv")
stopifnot(all(table(beard$genotype,beard$sex)==1L),
        setequal(beard[!is.na(gsm),mouse],c("306-1","602-2")),
        nrow(beard_words)==277L,sum(beard_words$is_NNCGN)==64L,
        sum(beard_words$is_5mer)==256L)
mellen <- fresh("mellen.tsv")
stopifnot(nrow(mellen)==6L,all(mellen$study=="SRP100972"),
          identical(mellen$gsm,paste0("GSM",2517044:2517049)),
          all(mellen[assay=="MethylC",oxidation]=="NO"),all(mellen[assay=="oxBS",oxidation]=="YES"),
          all(fresh("piccolo.tsv")$n==0L))
cat("14,753 complete original prefix records, four genotype fractions, 32 Beard columns and six sorted granule records verified.\n")
cat("Piccolo Fig. 2 supplement shows an aggregate percentage. No per-site table found here.\n")
