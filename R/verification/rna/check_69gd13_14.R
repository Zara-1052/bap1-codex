# verification/rna/check_69gd13_14.R
# Rscript verification/rna/check_69gd13_14.R from research/R in mariner_env
# Require every discrete field exactly. Allow 1e-13 percentage point
# for the final lane and pooled ratios from exact integers.
source("shared/formats.R")
source("shared/precision.R")
out <- "69_granule_dna"
tables <- file.path(out,"tables")
old <- "../investigations/granule_dna/results"
proof <- "verification/rna"
replay <- Sys.getenv("GRANULE_CONTROLS_REPLAY",file.path(proof,"iterations/granule/lambda"))
controls <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/granule_dna/controls")
ranges <- read.delim(file.path(tables,"control_ranges.tsv"))
stopifnot(identical(ranges,read.delim(file.path(old,"control_ranges.tsv"))))
headers <- read.delim(file.path(tables,"control_hits.tsv"))
input <- read.delim(file.path(tables,"control_probes.tsv"))
verified <- list()
for (run in ranges$run) {
  folder <- file.path(controls,paste0(run,"_prefix"))
  ref <- read_parquet(file.path(folder,"calls.parquet"))
  receipt <- jsonlite::read_json(file.path(folder,"complete.json"),simplifyVector=TRUE)
  observed <- readRDS(file.path(out,"controls",paste0(run,".rds")))
  calls <- observed$calls
  support <- headers[headers$run==run,]
  stopifnot(nrow(ref)==receipt$n_calls,nrow(calls)==nrow(ref),identical(names(ref),names(calls)),
            all(support==receipt$diagnostic))
  for (key in names(ref)) {
    bad <- which(calls[[key]]!=ref[[key]])
    if (length(bad)) {
      print(rbind(ref[bad[1],],calls[bad[1],]))
      stop(run," differing ",key)
    }
  }
  stopifnot(nrow(observed$fragments)==input$candidates[input$run==run],
            sum(support$paired)==length(unique(calls$spot)))
  verified[[run]] <- data.frame(input[input$run==run,],fields=ncol(calls),all_calls_exact=TRUE,
                                diagnostic_exact=TRUE,source_ids_exact=TRUE)
}
counts <- read.delim(file.path(tables,"control_calls.tsv"))
source_ids <- read.delim(file.path(replay,"members.tsv"))
stopifnot(all(counts[c("run","rule","strand","context","ordered_sha")]==
              source_ids[c("run","rule","strand","context","ordered_sha")]),
          all(counts$calls==source_ids$n))
sampled <- read.delim(file.path(tables,"control_readback.tsv"))
stopifnot(identical(sampled,read.delim(file.path(replay,"readback.tsv"))))
cat(nrow(sampled),"control readback identities matched\n")
errors <- lapply(c("control_calls.tsv","control_by_assay.tsv"),function(file) {
  a <- read.delim(file.path(tables,file))
  b <- read.delim(file.path(old,file))
  fields <- setdiff(names(b),"pct")
  stopifnot(nrow(a)==nrow(b),all(a[fields]==b[fields]))
  delta <- abs(a$pct-b$pct)
  stopifnot(max(delta)<=1e-13)
  data.frame(file,records=nrow(b),discrete_fields=length(fields),
             exact_identities=TRUE,differences=sum(delta!=0),max_error=max(delta),row=which.max(delta))
})
print(do.call(rbind,errors))
write_precise(do.call(rbind,verified),file.path(proof,"69gd13.tsv"))
write_precise(do.call(rbind,errors),file.path(proof,"69gd14.tsv"))
