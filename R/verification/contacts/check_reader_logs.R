# Rscript verification/contacts/check_reader_logs.R
# Identify the early map-reader probes without assuming a library from
# the timestamp. The two logs omit the actual commands. Compare the last
# recorded probe with retained map headers and centered blocks separately.
source("verification/contacts/compare.R")
source("36_architecture/megabases.R")
suppressPackageStartupMessages(library(strawr))
samples <- fread("30_loops/tables/juicer_libraries.tsv")
root <- "../reviews/audit_contacts"
log <- readLines(file.path(root,"straw_probe.log"))
initial <- readLines(file.path(root,"straw_info.log"))
compiled <- readLines(file.path(root,"compile.log"))
checks <- list()

# 1. Check all 12 current Juicer maps against the size and twelve
# chromosome 19 sparse examples at 5 kb. The header and allowed
# resolutions do not identify a sample on their own.
six <- function(x) fread(text=paste0(paste(x,collapse="\n"),"\n"),
      header=FALSE,strip.white=TRUE,col.names=c("row","x","y","counts"))
test <- rbind(six(log[6:11]),six(log[13:18]))
first <- fread(text=paste0(paste(initial[7:12],collapse="\n"),"\n"),
          header=FALSE,col.names=c("row","index","name","length"))
resolution <- scan(text=paste(sub("^.*?\\] +","",compiled[1:2]),collapse=" "),quiet=TRUE)
sample_counts <- function(i) {
    path <- samples$file[i]
    h <- as.data.table(readHicChroms(path))
    norms <- readHicNormTypes(path)
    resolutions <- readHicBpResolutions(path)
    pixels <- straw("NONE",path,"chr19","chr19","BP",5000L,matrix="observed")
    rows <- c(1:6,(nrow(pixels)-5L):nrow(pixels))
    observed <- data.table(row=rows,as.data.table(pixels[rows,]))
    selected <- all(vapply(names(test),function(nm) all(test[[nm]]==observed[[nm]]),TRUE))
    size <- as.numeric(object.size(pixels))
    labels <- all(h$name[1:6]==first$name & h$index[1:6]==first$index & h$length[1:6]==first$length)
    result <- data.table(stage=samples$stage[i],library=samples$library[i],pixels=nrow(pixels),
         bytes=size,first_six_chromosomes=labels,first_last=selected,columns=ncol(pixels),
         step=identical(as.numeric(resolutions),resolution),KR=setequal(norms,c("KR","NONE")))
    list(sample=result,rows=observed)
}
# Bound peak memory when reading several million pixel rows per map.
diagnostics <- parallel::mclapply(seq_len(nrow(samples)),sample_counts,mc.cores=2L)
table <- rbindlist(lapply(diagnostics,"[[","sample"))
print(table)
match_id <- which(table$first_last & table$first_six_chromosomes & table$step & table$KR)
stopifnot(length(match_id)==1L,table$bytes[match_id]==as.numeric(sub(" bytes$","",log[20])))
checks$display <- check_columns(diagnostics[[match_id]]$rows,test,"Juicer pixel rows")
write_precise(table,"verification/contacts/probe_libraries.tsv")
write_precise(diagnostics[[match_id]]$rows,"verification/contacts/probe_pixels.tsv")

# 2. Fractional sums printed below the Juicer test are distinct from raw
# pixel counts. Search all ages and resolutions in the older VC matrix.
windows <- fread("30_loops/historical/vc_windows.tsv.gz")
labels <- strsplit(trimws(log[23])," +")[[1]]
vc <- fread(text=paste0(paste(log[24:29],collapse="\n"),"\n"),
            header=FALSE,col.names=c("old_id",labels))
candidates <- windows[old_id %in% vc$old_id]
scores <- candidates[,.(n=.N,
    match=all(sprintf("%.4f",as.matrix(.SD))==sprintf("%.4f",as.matrix(vc[,..labels])))),
    by=.(age,resolution),.SDcols=labels]
print(scores)
write_precise(scores,"verification/contacts/probe_vc_scales.tsv")
winner <- scores[which(scores$match)]
stopifnot(nrow(winner)==1L)
selection <- windows[winner,on=c("age","resolution")][old_id %in% vc$old_id]
checks$VC <- check_columns(selection,vc,"earlier fractional sums",
    fields=names(vc),tolerance=5e-5)

# 3. The P22 logs contain a separate sparse 500 kb import test. Decode
# the genome name and chromosome metadata directly from the saved 4 KiB
# header. Only the coarser centered chromosome blocks now survive.
older <- readLines("../investigations/architecture/logs/straw_import.log")
path <- "/data2/codex/work/retained/architecture/first_hic"
header <- file(path,"rb")
stopifnot(readBin(header,"character",n=1L)=="HIC",
          readBin(header,"integer",n=1L,size=4L,endian="little")==8L)
offset <- readBin(header,"raw",n=8L)
genome <- readBin(header,"character",n=1L)
take_int <- function() readBin(header,"integer",n=1L,size=4L,endian="little")
note <- readBin(header,"character",n=2L*take_int())
nchrom <- take_int()
chrom <- rbindlist(lapply(seq_len(nchrom),function(i) {
    name <- readBin(header,"character",n=1L)
    data.table(name=name,bases=take_int())
}))
close(header)
stopifnot(startsWith(older[1],genome),
   identical(paste0(genome," [",paste(as.integer(readHicBpResolutions(path)),collapse=", "),"]"),older[1]),
   identical(paste0("[",paste(sprintf("('%s', %d)",chrom$name[1:3],chrom$bases[1:3]),collapse=", "),"]"),older[2]))
write_precise(chrom,"verification/contacts/probe_chromosomes.tsv")
manifest <- fread("36_architecture/tables/chd4_manifest.tsv")[chr1=="chr1" & chr2=="chr1"]
grid <- readRDS("36_architecture/tables/grid.rds")
probe <- scan(text=older[3],quiet=TRUE)
index <- megabase_index(c("chr1","chr1"),probe[3:4],grid)
cell <- contact_cell(index[1],index[2])
at_origin <- vapply(manifest$sample,function(id) {
    counts <- readRDS(file.path("36_architecture/tables/chd4",paste0(id,".rds")))
    as.numeric(counts[cell])
},0.)
manifest[,measured:=unname(at_origin)]
manifest[,same:=measured==probe[5]]
print(manifest[,.(sample,measured,same)])
write_precise(manifest,"verification/contacts/probe_chd4.tsv")
stopifnot(sum(manifest$same)==1L)
write_comparisons(checks,"reader_logs.tsv")
