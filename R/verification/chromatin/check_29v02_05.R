source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
# 29v02–05. All counts, file identities and record fields exact.
# Two double-precision quotients may round differently at the final bit.
out <- "29_visibility/tables"
source("29_visibility/map_same_mates.R")
pilot <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"scratch/polycomb/mask_pairs/pilot")
compare_tables("29v02_chrom",new("reference_mask_by_chrom.tsv"),old("reference_mask_by_chrom.tsv"),
   "chrom","new_hard_prop",atol=2e-16)
logs <- readLines(file.path(reference,"../logs/reference_mask.log"))
groups <- grep("^(autosomes|shared|all) ",logs,value=TRUE)
expected <- rbindlist(lapply(groups,function(line) {
  input <- strsplit(line," ",fixed=TRUE)[[1L]]
  values <- as.numeric(gsub("[,}]","",input[c(3,5,7,9,11,13,14,15)]))
  data.table(group=input[1L],bp=values[1L],inspect_N=values[2L],lab_N=values[3L],core_N=values[4L],
    new_hard_mask=values[5L],mismatch_not_N=values[6L],masked=values[7L],available=values[8L])
}))
compare_tables("29v02_groups",new("reference_mask_totals.tsv"),expected,"group",c("masked","available"),atol=2e-16)
compare_tables("29v02_files",new("reference_mask_inputs.tsv"),old("reference_mask_inputs.tsv"),"path")
compare_tables("29v02_index",new("mask_h3k27_indices.tsv",chars="mtime"),
    old("mask_h3k27_indices.tsv",chars="mtime"),"path")
stopifnot(mask_hash(file.path(out,"mask_h3k27_indices.tsv"))==mask_hash(file.path(reference,"mask_h3k27_indices.tsv")))
x <- new("mask_h3k27_libraries.tsv")
y <- old("mask_h3k27_libraries.tsv")
stopifnot(identical(x$run_accession,y$run_accession))
compare_tables("29v03_roster",x,y,"run_accession")
input <- new("mask_h3k27_sources.tsv")
manifest <- old("mask_h3k27_sources.tsv")
stopifnot(all(vapply(manifest$path,mask_hash,"")==manifest$sha256),
   all(vapply(input$path,mask_hash,"")==input$sha256),identical(input$sha256[4:7],manifest$sha256[4:7]))
for (i in 1:3) {
  d <- fread(input$path[i],na.strings=c("NA",""),integer64="double")
  a <- fread(manifest$path[i],na.strings=c("NA",""),integer64="double")
  key <- c("run_accession","accession","run_accession")[i]
  compare_tables(paste0("29v03_input",i),d,a,key)
}

# uint32 spot, first, second followed by widths and four byte
# fields. Decode the independent original .core files as well.
decode <- function(path,size) {
  bytes <- as.integer(readBin(path,"raw",n=file.size(path)))
  stopifnot(length(bytes)%%size==0L)
  b <- matrix(bytes,nrow=size)
  word <- function(i,width) as.numeric(crossprod(256^(0:(width-1L)),b[i+seq_len(width),,drop=FALSE]))
  if (size==12L) return(data.table(left=word(0L,4L),span=word(4L,2L),ch=b[7,],mapq=b[8,],forward=b[9,]))
  data.table(spot=word(0L,4L),first=word(4L,4L),second=word(8L,4L),len1=word(12L,2L),
     len2=word(14L,2L),ch=b[17,],mapq=b[18,],forward=b[19,],state=b[20,])
}
positions <- readRDS(file.path(out,"probe_positions.rds"))
probe <- readRDS(file.path(out,"probe_pairs.rds"))
archived <- old("mask_h3k27_parser.tsv")
counts <- new("probe_parser.tsv")
compare_tables("29v04_counts",counts,archived[,names(counts),with=FALSE],"reference")
for (ref in mask_labels) {
  z <- positions[[ref]]
  rec <- archived[reference==ref]
  path <- file.path(pilot,paste0(ref,".bin"))
  stopifnot(mask_hash(path)==rec$binary,mask_hash(file.path(retained,"mask_pairs/mask_pairs"))==rec$spot_counter,
     mask_hash(file.path(retained,"../fragments/pairs"))==rec$core_counter)
  merged <- decode(path,20L)
  partial <- rbindlist(lapply(c(0L,1732L),function(i) decode(file.path(pilot,paste0(ref,"_part",i,".bin")),20L)))
  stopifnot(identical(z$spot,as.integer(merged$spot)),identical(merged,partial),rec$pysam==nrow(z))
  compare_tables(paste0("29v04_",ref),z[,!"tlen_disagree"],merged,"spot")
  core <- decode(file.path(pilot,paste0(ref,".core")),12L)
  model <- z[ch %in% 1:19,.(left=pmin(first,second),span=pmax(first+len1,second+len2)-pmin(first,second),
            ch,mapq,forward)]
  stopifnot(nrow(core)==rec$core_parser)
  compare_tables(paste0("29v04_core_",ref),model[,i:=.I],core[,i:=.I],"i")
}
# Check that the newly remapped probe actually occurs at the start of
# the larger paired file, including failures. No inferred read names.
early <- as.data.table(read_parquet(file.path(retained,"mask_pairs",paste0(x$run_accession[1],".parquet"))))[1:5000]
compare_tables("29v04_first",probe,early,"spot")
history <- new("mapping_receipts.tsv")
blocks <- new("mapping_chunks.tsv")
ranges <- new("ranges.tsv")
used <- ranges[run %in% history$run]
for (id in history$run) {
  file <- function(kind) jsonlite::fromJSON(file.path(retained,"mask_pairs",paste0(id,"_",kind,".json")))
  stopifnot(all(file("trim")$ranges==as.matrix(used[run==id,.(stratum,start,end)])))
}
observed <- rbindlist(lapply(history$run,function(id)as.data.table(jsonlite::fromJSON(
        file.path(retained,"mask_pairs",paste0(id,"_complete.json"))))))
compare_tables("29v05_final",history,observed,"run")
stopifnot(nrow(blocks)==52L,sum(blocks$n)==2*sum(observed$posttrim))
cat(nrow(used),"recorded intervals identical.",sum(history$posttrim),"surviving spots in",nrow(history),
    "completed profiles. Independently realigned the 5,000-pair probe only.\n")
