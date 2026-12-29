source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
reference <- "../reviews/opus_audit/parmar_method/results"
out <- "29_parmar_method/tables"
verify <- file.path(dirname(reference),"verify/results")
source("29_parmar_method/length_scaling.R")
# Recover headers and flags independently from the literal historical log.
p <- readLines(file.path(dirname(reference),"logs/provenance_checks.log"))
rows <- grep("^/data[2]?/rs_256",p,value=TRUE)
expected <- rbindlist(lapply(strsplit(rows,"\t"),function(x) {
  z <- sub("^[^=]+=","",x)
  data.table(path=z[1],mode=z[2],body=as.integer(z[3]),up=as.integer(z[4]),down=as.integer(z[5]),
     bin=as.integer(z[6]),mdz=as.logical(z[7]),skipz=as.logical(z[8]),n_regions=as.integer(z[9]),samples=z[10])
}))
header <- new("workbook/matrix_headers.tsv")
fields <- names(expected)
compare_tables("29pm15_headers",header[,..fields],expected,"path")
versions <- new("workbook/script_versions.tsv")
stopifnot(!anyNA(versions$md5),identical(versions$md5[1:5],versions$md5[6:10]),
          versions$md5[13L]==versions$md5[14L])
# The published code has inconsistent indentation. The other copy
# compiles but references undefined variables at worksheet assembly.
# Inspect both without executing their interactive file writes.
builtins <- reticulate::import_builtins(convert=FALSE)
compile_file <- function(path) {
  source <- paste(readLines(path,warn=FALSE),collapse="\n")
  tryCatch({builtins$compile(source,path,"exec"); "ok"},error=function(e) conditionMessage(e))
}
old <- compile_file(versions$path[1])
local <- compile_file(versions$path[3])
print(c(old,local))
stopifnot(grepl("TabError",old),local=="ok")
for (j in c(1,3)) {
  lines <- readLines(versions$path[j],warn=FALSE)
  stopifnot(sum(grepl("controls|mutants",lines))==1,
        any(grepl("sorted(controls) + sorted(mutants)",lines,fixed=TRUE)))
}
# Compare a real pre-existing H2A.Z workbook with both sums. Excel
# contains one last rounded decimal result after 2,000 serial additions.
# The conservative forward-error bound for positive values is
# 2,001 machine epsilons relative plus 1e-12 absolute.
folder <- "/data2/rs_256/genomewide_plots/260417_ap_h2az_genotype_quant_upreg"
book <- list.files(folder,pattern="[.]xlsx$",full.names=TRUE)
stopifnot(length(book)==1L)
deposited <- as.data.table(readxl::read_excel(book))
columns <- new("workbook/libraries.tsv")
stopifnot(identical(names(deposited)[-1],columns$name))
cells <- melt(deposited,id.vars="Coordinate",variable.name="name",value.name="historical",variable.factor=FALSE)
tallies <- new("workbook/worksheet_tallies.tsv.gz")
compare_tables("29pm14_workbook",tallies[,.(Coordinate,name,historical)],cells,
    c("Coordinate","name"),"historical",1e-12,2001*.Machine$double.eps,thresholds=list(historical=0))
stopifnot(max(abs(tallies$corrected+tallies$added-tallies$historical))<1e-9)
print(tallies[,.(n=.N,changed=sum(added>0),zeroes=sum(corrected==0 & added>0),max_change=max(relative,na.rm=TRUE))])

# Validate an additional direct deepTools run on actual BED12 rows,
# including both strands and the highest changes in q value. The
# validation sample used three-column BEDs, which lack strand.
variants <- readRDS(file.path(out,"format_variants.rds"))
regions <- new("eligibility.tsv.gz")
libs <- new("libraries.tsv")
changes <- new("fits/tally_changes.tsv.gz")
x <- fread("/data/rs_256/genomewide_plots/UCSC-protein_coding_genes.bed",header=FALSE)
ids <- make.unique(paste0(x$V1,":",x$V2,"-",x$V3))
largest <- changes[panel=="pcgenes" & variant=="text_alternating_overlap"][order(-abs(q_before-q_after))]
draw <- unique(c(which(x$V6=="+")[1:5],which(x$V6=="-")[1:5],match(head(largest$region,15),ids)))
stopifnot(!anyNA(draw))
dir <- tempfile("pm_strand_")
dir.create(dir)
bed <- file.path(dir,"selected.bed")
fwrite(x[draw],bed,sep="\t",col.names=FALSE)
tool <- Sys.getenv("BAP1_COMPUTEMATRIX","/home/ubuntu/miniconda3/envs/deeptools_env/bin/computeMatrix")
Sys.setenv(MPLCONFIGDIR=dir)
order <- as.vector(rbind(1:6,7:12))
args <- c("scale-regions","-p",1L,"-R",bed,"-S",libs$plotted[order],"--upstream",0,"--downstream",0,
    "--regionBodyLength",20000,"--binSize",10,"--missingDataAsZero","--skipZeros",
    "-o",file.path(dir,"matrix.gz"),"--outFileNameMatrix",file.path(dir,"matrix.tab"),
    "--outFileSortedRegions",file.path(dir,"sorted.bed"))
cat(tool,paste(args,collapse=" "),"\n")
stopifnot(system2(tool,args)==0)
sorted <- fread(file.path(dir,"sorted.bed"),header=TRUE)
stopifnot(setequal(sorted$name,x$V4[draw]),nrow(sorted)==length(draw))
genes <- regions[set=="pcgenes"]
index <- match(sorted$name,genes$identifier)
stopifnot(all(genes$start[index]==sorted$start),all(genes$end[index]==sorted$end),
          identical(x$V6[index],sorted$strand))
index <- which(regions$set=="pcgenes")[index]
body <- readLines(file.path(dir,"matrix.tab"))[-(1:3)]
m <- t(vapply(body,function(line) scan(text=line,what=double(),sep="\t",quiet=TRUE),numeric(24000)))
check <- list()
for (j in seq_along(order)) {
  first <- (j-1L)*2000L+1L
  last <- j*2000L
  a <- rowSums(m[,first:last])
  b <- rowSums(m[,first:min(last+1L,ncol(m))])
  check[[j]] <- data.table(name=sorted$name,strand=sorted$strand,library=libs$lib[order[j]],
     expected_corrected=a,expected_earlier=b,calculated=variants$text[index,order[j]],
     calculated_earlier=variants$text_alternating_overlap[index,order[j]])
}
table <- rbindlist(check)
write_precise(table,"verification/chromatin/fields/29pm13_strands.tsv")
compare_tables("29pm13_strands_rounded",table[,.(name,strand,library,x=calculated,y=calculated_earlier)],
    table[,.(name,strand,library,x=expected_corrected,y=expected_earlier)],
    c("name","strand","library"),c("x","y"),1e-9,1e-14)
cat("Confirmed the actual laboratory worksheet and both strand orientations on independent BED12 rows\n")
