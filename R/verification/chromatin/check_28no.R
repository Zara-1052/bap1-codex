# verification/chromatin/check_28no.R
# Exact accessions, routes, mates, reference lengths, source and index
# hashes, every GFF exclusion interval and the archived merged BED.
# Working directory: research/R
# Rscript verification/chromatin/check_28no.R

source("verification/chromatin/compare_tables.R")
source("shared/precision.R")
out <- "28_spike/tables"
archive <- "../investigations/ub_composition/spike"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
old <- file.path(work,"scratch/opus/spike")
for (role in c("pilot","expansion")) {
  file <- paste0(role,"_libraries.tsv")
  x <- fread(file.path(out,"input",file),na.strings=c("NA",""))
  y <- fread(file.path(archive,file),na.strings=c("NA",""))
  stopifnot(identical(x$library,y$library))
  compare_tables(paste0("28_",role,"_inputs"),x,y,"run")
}
a <- fread(file.path(out,"input/prefix_receipts.tsv"),na.strings="NA")
for (lib in a$library) {
  names <- strsplit(readLines(file.path(archive,"logs/per_library",paste0(lib,".pairs.tsv"))),"\t")[[1L]]
  observed <- a[library==lib]
  stopifnot(observed$n_R1==as.numeric(names[2L]),observed$n_R2==as.numeric(names[3L]),
            observed$pairs_checked==as.numeric(names[4L]),observed$name_mismatches==as.numeric(names[5L]),
            observed$first_read==names[6L])
  logged <- scan(file.path(archive,"logs/per_library",paste0(lib,".counts.tsv")),what="",quiet=TRUE)
  stopifnot(all(as.numeric(logged[-1L])==unlist(observed[,.(trimmed_pairs,mouse_sub_pairs,candidate_pairs)])))
}
print(a[,.(n=.N,checked=sum(pairs_checked),mismatches=sum(name_mismatches))])
lanes <- fread(file.path(out,"input/flowcells.tsv"),na.strings="NA")
saved <- fread(file.path(archive,"results/expansion/flowcells.tsv"))
joined <- merge(lanes,saved,by=c("library","source"),suffixes=c("_observed","_archived"))
stopifnot(nrow(joined)==nrow(saved),all(joined[source=="sra_spot_name",is.na(flowcell_lane_observed)]))
compare_tables("28_flowcells",lanes[source=="pair_check_first_read"],saved[source=="pair_check_first_read"],"library")
write_precise(joined,"verification/chromatin/28_flowcell_limits.tsv")
cat("The four SRA spot-name lanes are retained metadata only.\n")
routes <- fread(file.path(out,"input/expansion_libraries.tsv"),na.strings="NA")
base <- file.path(archive,"logs/expansion")
history <- readLines(file.path(base,"expansion_run.log"))
later <- readLines(file.path(base,"expansion_sra_run.log"))
names_in <- function(lines,pattern) sub("^[A-Z]+ ([^ ]+).*","\\1",grep(pattern,lines,value=TRUE))
stopifnot(setequal(names_in(history,"^DONE "),routes[route=="s3_submitter",library]),
          setequal(names_in(history,"^SKIP "),routes[route=="sra_normalized",library]),
          setequal(names_in(later,"^DONE "),routes[route=="sra_normalized",library]))
cat("All three first-attempt skips and eventual successful routes and both reuses verified.\n")

# The original mask's merged geometry is independently supplied, but
# the exact gap setting is absent. Test the GFF-derived raw and bridged
# intervals against both retained references separately.
input <- file.path(out,"reference")
meta <- fread(file.path(input,"references.tsv"))
source <- fread(file.path(archive,"refs/checksums.md5"),header=FALSE,col.names=c("md5","file"))
source <- source[!grepl("[.]sra$",file)]
compare_tables("28_spike_references",meta[file %in% source$file,.(md5,file)],source,"file")
for (name in c("nonmouse","vectors")) {
  ids <- meta[grepl(paste0("^",name,".*[.]bt2$"),file)]
  resequenced <- unname(tools::md5sum(file.path(old,"refs",ids$file)))
  stopifnot(nrow(ids)==6L,identical(resequenced,ids$md5))
  cat(name,"all six index components identical\n")
}
sizes <- fread(file.path(archive,"refs/nonmouse_contigs.tsv"),header=FALSE,col.names=c("contig","size_bp"))
compare_tables("28_spike_contigs",file.path(input,"nonmouse_contigs.tsv"),sizes,"contig")
bed <- function(file) fread(file,header=FALSE,col.names=c("chrom","start","end","kind"))
raw <- fread(file.path(input,"features.tsv"))
raw <- raw[,.(chrom="ecoli_MG1655",start=lo,end=hi,kind)]
compare_tables("28_spike_guards",raw,bed(file.path(old,"refs/mask_raw.bed")),c("start","end"))
compare_tables("28_spike_mask",file.path(input,"bridged_mask.tsv"),bed(file.path(archive,"refs/ecoli_mask.bed")),c("start","end"))
