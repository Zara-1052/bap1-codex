# Rscript verification/external/check_54ef.R
# Exact candidate decisions, per-call keys, bases and qualities.
source("shared/formats.R")
source("verification/core/compare.R")
source("shared/precision.R")
source("shared/geo_records.R")
tables <- "54_tissue/tables"
ref <- "../investigations/sequence/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/sequence")
checks <- list()
checks$prefix <- compare_tables(file.path(tables,"gu_prefix_first.tsv"),file.path(ref,"gu_prefix_first.tsv"),"prefix")
screen <- read_tsv(file.path(tables,"control_screen.tsv"))
blocks <- read_tsv(file.path(tables,"gu_blocks.tsv"))
counts <- read_tsv(file.path(ref,"gu_counts_final.tsv"))
checks$screen <- compare_tables(screen,counts[names(screen)],"screen",c("run","block","name","reverse"))
pilot <- list()
for (i in seq_len(nrow(blocks))) {
  b <- blocks[i, ]
  label <- paste0(b$run,"_",b$block)
  folder <- file.path(retained,"em_ranges",label)
  original <- file.path(folder,"calls.parquet")
  meta <- jsonlite::fromJSON(file.path(folder,"complete.json"))
  stopifnot(file_sha(original)==meta$products[["calls.parquet"]])
  calls <- readRDS(file.path("54_tissue/calls",paste0(label,".rds")))$calls
  stopifnot(nrow(calls)==meta$n_calls)
  checks[[label]] <- compare_tables(calls,read_parquet(original),label)
  cat(label,nrow(calls),"calls\n")
  if (b$block!="prefix" || !b$run %in% c("SRR16892995","SRR13360092")) next
  tag <- if (b$run=="SRR16892995") "sorted_first" else "whole_first"
  primary <- file.path(retained,"gu",paste0(b$run,"_calls.parquet"))
  info <- jsonlite::fromJSON(sub(".parquet$",".json",primary))
  receipt <- read_tsv(file.path(tables,"gu_prefix_first.tsv"))
  digests <- receipt$sha256[receipt$run==b$run]
  stopifnot(identical(digests,c(info$key$first,info$key$second)),file_sha(primary)==info$sha256,
            info$key$program==file_sha(file.path(retained,"gu/check_em")),info$key$reference==meta$label$reference)
  row <- data.frame(as.data.frame(info$key),sha256=file_sha(primary),bytes=file.size(primary))
  checks[[paste(tag,"file")]] <- compare_tables(row,file.path(ref,paste0("gu_files_",tag,".tsv")),paste(tag,"file"))
  hits <- screen[screen$run==b$run & screen$block=="prefix",1:7]
  checks[[paste(tag,"hits")]] <- compare_tables(hits,file.path(ref,paste0("gu_hits_",tag,".tsv")),paste(tag,"hits"))
  ena <- read_parquet(primary)
  checks[[tag]] <- compare_tables(calls,ena,tag)
  # The archived ENA probe and input FASTQs are unavailable. Recheck
  # those calls using candidate SRA reads and quantify probe limits separately.
  pilot[[tag]] <- data.frame(run=b$run,ena_sha256=file_sha(primary),sra_sha256=file_sha(original),
           n_probe=length(readLines(file.path(folder,"raw.probe"))),paired=length(unique(calls$spot)),
           matching_calls=nrow(calls),q_equal=sum(calls$phred==ena$phred),
           q20_equal=sum((calls$phred>=20)==(ena$phred>=20)),python_direct=sum(calls$spot<=750000))
}
pilot <- do.call(rbind,pilot)
checks$pilot <- compare_tables(pilot,read_tsv(file.path(ref,"control_check_2.tsv"))[names(pilot)],"pilot","run")
write_precise(pilot,"verification/external/54ef_pilot.tsv")
save_comparison(do.call(rbind,checks),"verification/external/54ef.tsv")
