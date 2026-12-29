# 54_biochemical_review/section_54b10c_reading_sources.R
# Which reading attempts yielded a usable copy at the time of review?
# Unit    One logged attempt per accession and interface, including retries.
# Inputs  Six archive logs, frozen reading metadata and the locally available source documents.
# Outputs tables/reading_attempts.tsv, reading_records.tsv and reading_checks.tsv.
# From research/R in mariner_env run
# Rscript 54_biochemical_review/section_54b10c_reading_sources.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("54_biochemical_review/reading_copies.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
source_dir <- "../reviews/strand_biology"
chapter <- "54_biochemical_review"
tables <- file.path(chapter,"tables")
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
paths <- c(shared=file.path(work,"downloads/literature"),
           polycomb=file.path(work,"retained/polycomb/downloads/literature"),
           mechanism=file.path(work,"scratch/synthesis_mechanism/downloads/literature"),
           review=file.path(work,"scratch/strand_biology"))
logs <- c("read_pmc","read_pmc_retry","read_xml","read_xml_extra","read_xml_related","read_xml_archive")
index <- read.delim(file.path(chapter,"inputs/reading_index.tsv"))
raw_files <- read.delim(file.path(chapter,"inputs/article_inputs.tsv"))

# 1. Keep the failure reason and the original URL. One accession may
# have succeeded in another pass even after an HTTP or ID failure.
attempts_for <- function(log) {
  lines <- readLines(file.path(source_dir,paste0(log,".log")))
  kind <- if (startsWith(log,"read_pmc")) "pmc" else "xml"
  bind_rows(lapply(strsplit(lines," ",fixed=TRUE),function(parts) {
    url <- parts[2]
    id <- regmatches(url,regexpr("PMC[0-9]+",url))
    ok <- grepl("^[0-9]+$",parts[3])
    data.frame(log,format=kind,utc=parts[1],url,pmcid=id,ok,
      problem=if (ok) NA_character_ else paste(parts[-(1:3)],collapse=" "),
      response_bytes=if (ok) as.integer(parts[3]) else NA_integer_,
      response_sha256=if (ok && kind=="xml") parts[4] else NA_character_,
      doi=if (ok) parts[if (kind=="pmc") 4 else 5] else NA_character_,
      pmid=if (ok && kind=="xml") parts[6] else NA_character_)
  }))
}
attempts <- bind_rows(lapply(logs,attempts_for))
print(table(attempts$log,attempts$ok))
print(table(attempts$problem))
print(filter(attempts,pmcid=="PMC11830040") %>% select(log,ok,problem,doi))
valid <- filter(attempts,ok)
key <- c("format","pmcid")
unsaved <- anti_join(valid,index,by=key)
unlogged <- anti_join(index,valid,by=key)
stopifnot(nrow(unsaved)==0L,nrow(unlogged)==0L)
records <- left_join(valid,index,by=key,relationship="one-to-one")
write_precise(attempts,file.path(tables,"reading_attempts.tsv"))
write_precise(records,file.path(tables,"reading_records.tsv"))

# 2. Only some response files survive. Reapply the two recorded
# parsers where possible. A saved text alone cannot verify the parser.
raw_files$path <- file.path(paths[raw_files$collection],raw_files$local)
enough <- inner_join(raw_files,records,by=key,relationship="many-to-one")
stopifnot(nrow(enough)==nrow(raw_files),all(enough$bytes==enough$response_bytes),
          all(is.na(enough$response_sha256)|enough$sha256==enough$response_sha256))
unavailable <- anti_join(records,enough,by=key)
print(table(unavailable$format))
checks <- bind_rows(lapply(seq_len(nrow(enough)),function(i) {
  row <- enough[i,]
  if (digest::digest(file=row$path,algo="sha256")!=row$sha256)
    stop("Changed response ",row$path)
  result <- if (row$format=="pmc") bioc_reading(row$path,row$pmcid) else
                                    xml_reading(row$path,row$pmcid)
  data.frame(row[c("format","pmcid","collection","local")],result)
}))
write_precise(checks,file.path(tables,"reading_checks.tsv"))
cat(nrow(attempts),"attempts,",nrow(records),"reading files and",
    n_distinct(checks$sha256),"unique reconstructed texts in",tables,"\n")
