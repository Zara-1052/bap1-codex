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
out <- "29_visibility/tables"
source("29_visibility/fragment_visibility.R")
segments <- added_mask()
sizes <- fread("04_reference/tables/sequence.tsv")
counts <- rbindlist(lapply(names(segments),function(chr) {
   m <- segments[[chr]]
   data.table(chrom=chr,bases=sizes[chrom==chr,length],
         hard_hidden=sum(m$end-m$start),segments=nrow(m))
}))
compare_tables("29v06_segment_numbers",counts,old("mask_segments.tsv"),"chrom")
sources <- old("mask_segment_sources.tsv")
stopifnot(all(vapply(sources$path,mask_hash,"")==sources$sha256),all(file.size(sources$path)==sources$size))
probe <- readRDS(file.path(out,"probe_counts.rds"))
stopifnot(probe$checks==464L,nrow(new("probe_contacts.tsv.gz"))==6993L)
keys <- list(states=c("run","hard","full"),recovery=c("run","contact","size","reference"),
             blocks=c("run","block"),metrics="run",proofs="run")
for (set in c("probe","pilot","adult")) {
  for (field in names(keys)) {
    if (set=="probe" && !field %in% c("states","recovery")) next
    name <- paste0("mask_",set,"_",field,".tsv")
    x <- new(name)
    y <- old(name)
    if (field=="proofs") {
      stopifnot(all(y$script==mask_hash("../investigations/polycomb/code/mask_quantify.py")),
          all(y$windows==mask_hash(file.path(reference,"mask_windows.tsv.gz"))),
          all(y$units==mask_hash(file.path(reference,"mask_units.tsv.gz"))))
      y <- y[,.(run,checks,direct)]
    }
    compare_tables(paste0("29v06_",set,"_",field),x,y,keys[[field]])
  }
}
# The historical pandas groupby sorted units; 29w03 retains the
# first-occurrence order. NPZ stores a matrix without row labels.
# Require the four-key bijection before matching any values.
keys <- c("key","chrom","panel","region")
units <- fread(file.path(window_path,"mask_units.tsv.gz"))
original <- old("mask_units.tsv.gz")
index <- original[units,on=keys,which=TRUE]
stopifnot(!anyDuplicated(index),setequal(index,seq_len(nrow(original))),
   all(units$bp==original$bp[index]),all(units$masked==original$masked[index]))
write_precise(cbind(units[,..keys],row=seq_len(nrow(units)),archived_row=index),
              "verification/chromatin/29v07_unit_index.tsv.gz")
proof <- old("mask_adult_proofs.tsv")
values <- rbindlist(lapply(seq_len(nrow(proof)),function(i) {
  id <- proof$run[i]
  file <- file.path(retained,"mask_pairs",paste0(id,"_counts.npz"))
  stopifnot(proof$sha[i]==mask_hash(file))
  reference <- read_npz(file,"values")$values[index,,drop=FALSE]
  x <- readRDS(file.path(out,"adult_counts",paste0(id,".rds")))
  stopifnot(identical(dim(x),dim(reference)),identical(colnames(x),mask_modes))
  if (!all(x==reference)) {
    j <- which(x!=reference,arr.ind=TRUE)[1L,]
    stop(id," disagreeing unit ",j[1]," ",mask_modes[j[2]])
  }
  data.table(run=id,mode=mask_modes,comparisons=nrow(x),total=colSums(x),errors=colSums(x!=reference))
}))
write_precise(values,"verification/chromatin/29v07_count_cells.tsv")
cat("All",sum(values$comparisons),"integer count cells identical with",sum(proof$checks),
    "direct midpoint tests. Probe and single-library pilot verified separately.\n")
