# 56_strand_audit/section_56sa03_cycle_bias.R
# Could positions near the read ends carry different modification rates?
# Unit: a Bismark read position, mate, context and pilot library.
# Inputs: the four M-bias reports, splitting reports and Bismark library summary.
# Outputs: tables/cycles.tsv, cycle_inputs.tsv, cycle_rows.tsv and all_cycles.tsv.
# Working directory: research/R
# Rscript 56_strand_audit/section_56sa03_cycle_bias.R

suppressPackageStartupMessages(library(dplyr))
source("56_strand_audit/audit_inputs.R")
report <- read_methylation_report()
base <- file.path(bismark,"methylation_calls")
inputs <- list()
records <- totals <- positions <- list()
# 1. Keep the read starts after the reported trimming rule. These
# cycle totals cannot be assigned back to individual genomic CpGs.
for (sample in donors) {
  bias <- list.files(file.path(base,"mbias"),pattern=paste0(sample,".*[.]txt$"),full.names=TRUE)
  split_report <- list.files(file.path(base,"splitting_report"),pattern=paste0(sample,".*[.]txt$"),full.names=TRUE)
  stopifnot(length(bias)==1L,length(split_report)==1L)
  details <- paste(readLines(split_report,warn=FALSE),collapse="\n")
  terms <- c("v0.25.1","Ignoring first 2 bp of Read 2","Ignoring last 2 bp of Read 2",
             "No overlapping methylation calls specified")
  stopifnot(all(vapply(terms,grepl,TRUE,x=details,fixed=TRUE)))
  inputs[[sample]] <- data.frame(mouse=sample,kind=c("cycles","extraction"),name=basename(c(bias,split_report)),
                                sha256=c(file_sha(bias),file_sha(split_report)))
  text <- readLines(bias,warn=FALSE)
  starts <- grep("^(CpG|CHG|CHH) context",text)
  stopifnot(length(starts)==6L)
  combined <- list()
  for (j in seq_along(starts)) {
    begin <- starts[j]
    end <- if (j==length(starts)) length(text) else starts[j+1L]-1L
    key <- strsplit(text[begin]," ",fixed=TRUE)[[1]]
    context <- key[1]
    mate <- key[3]
    rows <- read.delim(text=paste(text[(begin+2L):end],collapse="\n"))
    names(rows) <- c("pos","m","u","pct","n")
    stopifnot(all(rows$pos==seq_len(nrow(rows))),all(rows$m+rows$u==rows$n))
    positions[[paste(sample,mate,context)]] <- data.frame(mouse=sample,mate,context,rows)
    # The first-base row is also included in the early range.
    ranges <- list(first=rows$pos==1,early=rows$pos<=8,interior=rows$pos>8 & rows$pos<=nrow(rows)-8,
                     late=rows$pos>nrow(rows)-8)
    for (label in names(ranges)) {
      x <- rows[ranges[[label]],]
      records[[length(records)+1L]] <- data.frame(mouse=sample,mate,context,range=label,
          start=min(x$pos),end=max(x$pos),m=sum(x$m),depth=sum(x$n),pct=100*sum(x$m)/sum(x$n))
    }
    if (context=="CpG") combined[[mate]] <- transform(rows,inside=ranges$interior)
  }
  # 2. Check both call totals against the library-level report.
  # Pool read counts before calculating all-cycle and interior rates.
  cpg <- bind_rows(combined)
  qc <- report[report$sample==sample,]
  stopifnot(sum(cpg$m)==qc[["Methylated CpGs"]],sum(cpg$u)==qc[["Unmethylated CpGs"]])
  totals[[sample]] <- data.frame(sample,all=100*sum(cpg$m)/sum(cpg$n),
                  central=100*sum(cpg$m[cpg$inside])/sum(cpg$n[cpg$inside]))
}
cycles <- bind_rows(records)
print(cycles %>% filter(context=="CpG") %>% select(mouse,mate,range,pct) %>%
         tidyr::pivot_wider(names_from=range,values_from=pct) %>% mutate(early_minus_interior=early-interior))
write_precise(cycles,file.path(strand_tables,"cycles.tsv"))
write_precise(bind_rows(positions),file.path(strand_tables,"cycle_rows.tsv"))
write_precise(bind_rows(totals),file.path(strand_tables,"all_cycles.tsv"))
write_precise(bind_rows(inputs),file.path(strand_tables,"cycle_inputs.tsv"))
cat("Saved",nrow(cycles),"mate, context and position summaries to",strand_tables,"\n")
