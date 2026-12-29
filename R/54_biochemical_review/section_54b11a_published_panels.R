# 54_biochemical_review/section_54b11a_published_panels.R
# How many linked Peg3 clones carried the reported asymmetric pattern?
# Unit    One colored clone marker in Patiño-Parrado Figure 5 or one supplementary table row.
# Inputs  The ten frozen public files listed by the review, djpeg and pdftotext.
# Outputs tables/panel_files.tsv, peg3_markers.tsv, peg3_counts.tsv, spacing.tsv and reaction_counts.tsv.
# From research/R in mariner_env run
# Rscript 54_biochemical_review/section_54b11a_published_panels.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
copies <- file.path(work,"scratch/strand_biology")
tables <- "54_biochemical_review/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
sources <- read.delim("../reviews/strand_biology/reading_files.tsv")
sources$file <- c("gao.pdf","peg.jpg","spacing.pdf","rav_f6.jpg","dukatz.pdf",
                  "gabel.xlsx","gse225372.xlsx","e51449.xml","e51449.jpg","e51449.docx")
sha <- function(f) digest::digest(file=f,algo="sha256",serialize=FALSE)
expected <- vapply(file.path(copies,sources$file),sha,"")
if (any(expected!=sources$sha256)) {
  print(sources[expected!=sources$sha256,])
  stop("Check public panel versions")
}
write_precise(sources,file.path(tables,"panel_files.tsv"))

# 1. Panel A reports absolute counts. Count the colored row markers
# independently in panels B (2C) and C (4C). Only blue denotes the
# asymmetric CpG 8–12 class. These are clones from a selected imprint.
# The decoder converts the original JPEG to RGB values without rescaling.
image <- file.path(copies,"peg.jpg")
ppm <- tempfile(fileext=".ppm")
status <- system2("djpeg",c("-pnm","-outfile",shQuote(ppm),shQuote(image)))
stopifnot(status==0L)
stream <- file(ppm,"rb")
header <- readLines(stream,n=3L)
stopifnot(identical(header,c("P6","796 903","255")))
rgb <- array(as.integer(readBin(stream,"raw",n=3L*796L*903L)),c(3L,796L,903L))
close(stream)

# Coordinates refer to the 796 by 903 review copy, counted from
# the top left starting at one. Consecutive dark pixels on the
# marker column form one row. Classify its center by dominant channel.
markers <- function(ploidy,x,range_y,cutoff=185) {
  values <- t(rgb[,x,range_y])
  ink <- apply(values,1,max)<cutoff
  run <- cumsum(c(1L,diff(ink)!=0))
  groups <- split(range_y[ink],run[ink])
  centers <- as.integer(vapply(groups,median,0))
  observed <- t(rgb[,x,centers])
  if (any(rowSums(observed==apply(observed,1,max))!=1)) stop("Ambiguous color in ",ploidy)
  color <- c("red","green","blue")[max.col(observed,ties.method="first")]
  data.frame(ploidy,row=seq_along(centers),x,y=centers,height=lengths(groups),
             R=observed[,1],G=observed[,2],B=observed[,3],color)
}
diploid <- markers("2C",383,186:504)
tetraploid <- markers("4C",782,54:885)
clones <- bind_rows(diploid,tetraploid)
print(filter(clones,color=="blue"))
fractions <- clones %>% group_by(ploidy) %>%
   summarise(n=n(),asymmetric=sum(color=="blue"),both=sum(color=="red"),
      neither=sum(color=="green"),percent=100*asymmetric/n,.groups="drop")
print(fractions)

# 2. A distance between two CGs is sometimes given in intervening
# bases. Read Emperle Table S1 and convert to the offset between the
# two plus-strand C starts. This is a coordinate check only.
pdf_page <- function(name,page) {
  system2("pdftotext",c("-layout","-f",page,"-l",page,shQuote(file.path(copies,name)),"-"),
          stdout=TRUE)
}
distance <- grep("^ +[0-9]+ +[ACGTN]+",pdf_page("spacing.pdf",14),value=TRUE)
gaps <- as.integer(sub("^ +([0-9]+).*","\\1",distance))
words <- gsub("[^ACGTN]","",distance)
starts <- gregexpr("CG",words,fixed=TRUE)
stopifnot(all(lengths(starts)==2L))
offset <- vapply(starts,function(x) as.integer(x[2]-x[1]),integer(1))
spacing <- data.frame(intervening=gaps,plus_C_offset=offset,review_example=gaps %in% c(9,12))
print(filter(spacing,review_example))

# 3. Re-read the two wild-type trials and the no-enzyme control
# before comparing the independently decoded counts in 54b09b.
page <- pdf_page("dukatz.pdf",13)
center <- grep("DNMT3A WT",page)
rows <- trimws(page[c(center-1L,center+1L,grep("no enzyme",page))])
numbers <- strsplit(sub("^no enzyme +","",rows)," +")
reaction <- data.frame(file=c("dukatz_r1","dukatz_r2","dukatz_control"),
   trial=vapply(numbers,"[","",1L),dose_uM=as.numeric(vapply(numbers,"[","",2L)),
   published_C=as.integer(vapply(numbers,"[","",3L)),
   other=as.integer(vapply(numbers,"[","",4L)),
   published_reads=as.integer(vapply(numbers,"[","",5L)),
   displayed_fraction=as.numeric(vapply(numbers,"[","",6L)))
stopifnot(all(reaction$published_C+reaction$other==reaction$published_reads))
print(reaction)
write_precise(clones,file.path(tables,"peg3_markers.tsv"))
write_precise(fractions,file.path(tables,"peg3_counts.tsv"))
write_precise(spacing,file.path(tables,"spacing.tsv"))
write_precise(reaction,file.path(tables,"reaction_counts.tsv"))
cat("Saved panel counts and coordinates in",tables,"\n")
