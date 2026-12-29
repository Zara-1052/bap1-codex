# Rscript verification/chromatin/check_25v3.R from research/R
# Verify every surviving compact label and multiplicity exactly. The
# original uncompressed dictionary was deleted. Its key-frequency and
# byte totals are reconstructions from the BAMs, not a byte comparison.
source("verification/chromatin/compare_tables.R")
inputs <- "25_assays/tables/revisions/prefix_dictionary"
early <- "verification/chromatin/iterations/25v3/initial_output"
reference <- "../investigations/ub_composition/other_assays/results"
saved <- "verification/chromatin/history/check_names"
dir.create(saved,showWarnings=FALSE)
counts <- fread(file.path(inputs,"counts.tsv"))
sizes <- fread(file.path(inputs,"sizes.tsv"))
frequency <- fread(file.path(inputs,"frequency.tsv"))
examples <- fread(file.path(inputs,"examples.tsv"))
stopifnot(nrow(counts)==16L,nrow(sizes)==16L,nrow(examples)==32L,
          !anyDuplicated(counts$sample),!anyDuplicated(sizes$sample))

# 1. Two paths to the same label, plus the retained compact JSON ----
by_sample <- fread("verification/chromatin/25c_prefixes.tsv")
raw <- rbindlist(lapply(c("RING1B_adult","H2AK119ub_P12"),function(name) {
  f <- file.path(reference,paste0("counts_",name,"_samtools.tsv"))
  d <- fread(f,select=c("sample","n_read1_q30_records","qname_prefixes"))
  rbindlist(lapply(seq_len(nrow(d)),function(i) {
    # The P12 table doubled JSON quotes inside a quoted TSV cell.
    # The compacted RING1B table already contains plain JSON.
    raw <- gsub('""','"',d$qname_prefixes[i],fixed=TRUE)
    decoded <- unlist(jsonlite::fromJSON(raw))
    stopifnot(length(decoded)==1L)
    data.table(sample=d$sample[i],prefix=names(decoded),n=unname(decoded),
               total=d$n_read1_q30_records[i],bytes=nchar(raw,type="bytes"))
  }))
}))
compare_tables("reference_labels",counts[,.(sample,prefix=repaired,n=reads)],raw[,.(sample,prefix,n)],
               c("sample","prefix"),directory=saved)
compare_tables("independent_labels",counts[,.(sample,prefix=revised,n=reads)],by_sample,
               c("sample","prefix"),directory=saved)
compare_tables("compact_bytes",sizes[,.(sample,total=records,bytes=revised_bytes)],
               raw[,.(sample,total,bytes)],"sample",directory=saved)
stopifnot(all(examples$earlier==sub("[.].*$","",examples$query)),
          all(examples$repaired==sub(":.*$","",examples$earlier)),
          all(examples$repaired==examples$revised))
indexed <- rbindlist(lapply(list.files("25_assays/tables/read1","[.]rds$",full.names=TRUE),
                  function(path) readRDS(path)$summary[,.(sample,records,shortened=names_shortened)]))
compare_tables("shortened",sizes[,.(sample,records,shortened)],indexed,"sample",directory=saved)

# 2. Verify the histogram update against the independent first run ----
# The older table recorded only one frequency in its reads column for
# each distinct multiplicity. The correction is keys times frequency.
prior <- fread(file.path(early,"frequency.tsv"))
paired <- merge(prior,frequency,by=c("sample","frequency","keys"),all=TRUE,
                suffixes=c("_first","_now"))
stopifnot(!anyNA(paired),all(paired$reads_first==paired$frequency),
          all(paired$reads_now==paired$frequency*paired$keys))
paired[,corrected:=reads_now!=reads_first]
fwrite(paired,file.path(saved,"histogram_changes.tsv"),sep="\t")
for (table in c("counts.tsv","sizes.tsv","examples.tsv")) {
  files <- file.path(c(early,inputs),table)
  stopifnot(uniqueN(unname(tools::md5sum(files)))==1L)
}
summary <- frequency[,.(initial_keys=sum(keys),records=sum(reads)),by=sample]
compare_tables("dictionary_totals",summary,sizes[,names(summary),with=FALSE],"sample",directory=saved)
totals <- sizes[,.(samples=.N,records=sum(records),initial_keys=sum(initial_keys),
                   earlier_bytes=sum(as.double(initial_bytes)),revised_bytes=sum(revised_bytes)),
                by=.(group=ifelse(startsWith(sample,"Ring1B"),"adult RING1B","P12 H2AK119ub"))]
fwrite(totals,file.path(saved,"totals.tsv"),sep="\t")
print(totals)
cat(sum(paired$corrected),"histogram cells repaired. All count, size and example tables otherwise byte-identical.\n")
