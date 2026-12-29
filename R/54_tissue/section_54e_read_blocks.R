# 54_tissue/section_54e_read_blocks.R
# Which parts of each Gu library were used to assess control recovery?
# Unit: a closed interval of one-based SRA spot numbers within a run.
# Inputs: 54a, supplement 2, four ENA receipts and retained SRA read ranges.
# Outputs: 54_tissue/tables/gu_{roster,blocks,range_inputs,prefix_first,other_mates}.tsv
# Working directory: research/R
# Rscript 54_tissue/section_54e_read_blocks.R

suppressPackageStartupMessages(library(dplyr))
source("shared/geo_records.R")
source("shared/precision.R")
tables <- "54_tissue/tables"
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
retained <- file.path(work,"retained/sequence")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
fasta <- file.path(repos,"mariner_hi-c/biomodal/emseq/EM-seq/assets/methylation_controls.fa")
meta <- read.delim(file.path(tables,"gu_sequencing.tsv"))
ena <- read.delim(file.path(tables,"gu_ena.tsv"))
publisher <- read.delim(file.path(tables,"gu_control_file.tsv"))
book <- file.path(work,"downloads/sequence/gu",publisher$file)
stopifnot(file_sha(book)==publisher$sha256)
slots <- c("prefix","quarter","half","last_quarter")
size <- c(2e6,1e7,1e7,1e7)

# 1. Match each workbook row by material, label, replicate and
# the exact number of pairs. Keep reported conversion separate
# from the number of protected control C's in the sampled reads.
published <- readxl::read_excel(book,sheet="Supplementary Table 2",range="B5:E20",
                  col_names=c("tissue","name","pairs","reported"))
name <- c(WT="WT","3a1KO"="Dnmt3a1 KO","3a2KO"="Dnmt3a2 KO","3a1dN"="Dnmt3a1DN KO")
stopifnot(identical(published$tissue[c(1,9)],c("Cortex","Neuronal nuclei")),
     identical(published$name,paste0(name[meta$genotype],"_0",meta$rep)),
     !anyDuplicated(meta$spots),all(meta$spots==published$pairs))
roster <- meta %>% mutate(reported=published$reported)
print(roster[c("gsm","run","material","genotype","rep","spots","reported")])
write_precise(roster,file.path(tables,"gu_roster.tsv"))

# 2. The two initial WT runs were inspected via fixed 170 MB ENA
# prefixes. Only receipts and calls survive for those byte ranges.
# A further 28-mate request was superseded by SRA spot selection.
mates <- left_join(ena,select(roster,gsm,run,reported),by=c("gsm","run"),relationship="many-to-one")
first <- mates %>% arrange(rep,match(genotype,c("WT","3a1KO","3a1dN","3a2KO")),desc(material),mate) %>%
  slice_head(n=4)
other <- mates %>% filter(!run %in% first$run) %>%
  arrange(rep,match(genotype,c("3a1KO","WT","3a1dN","3a2KO")),desc(material),mate)
prefix <- first %>% transmute(gsm,run,mate,bytes=170000000,source_bytes=size,source_url=url,
     sha256=vapply(paste0(run,"_",mate,"_prefix.json"),function(name)
         jsonlite::fromJSON(file.path(retained,"gu",name))$sha256,""),reported)
stopifnot(nrow(other)==28,all(table(mates$material,mates$genotype)==4))
write_precise(prefix,file.path(tables,"gu_prefix_first.tsv"))
write_precise(other,file.path(tables,"gu_other_mates.tsv"))

# 3. The start of each later interval is one plus the floored
# fraction of the complete spot count. The stored end is inclusive.
blocks <- bind_rows(lapply(seq_len(nrow(roster)),function(i) {
  row <- roster[i, ]
  offset <- floor((0:3)*row$spots/4)
  stopifnot(all(offset+size<row$spots),all(size<floor(row$spots/4)))
  data.frame(run=row$run,block=slots,start=offset+1,end=offset+size,pairs=size)
}))
print(head(blocks,8))
write_precise(blocks,file.path(tables,"gu_blocks.tsv"))
cat(sum(blocks$pairs),"pairs in original source ranges\n")

# 4. The read files retain both mates when at least one had an
# unambiguous candidate. Every interval also has a 1,024-pair
# consecutive probe taken before the control screen.
reference <- file_sha(fasta)
scanner <- file_sha(file.path(retained,"gu/stream_controls"))
validate_range <- function(i) {
  b <- blocks[i, ]
  lab <- roster[match(b$run,roster$run), ]
  folder <- file.path(retained,"em_ranges",paste0(b$run,"_",b$block))
  info <- jsonlite::fromJSON(file.path(folder,"complete.json"))
  s <- info$label
  stopifnot(s$run==b$run,s$slot==b$block,s$sra_md5==lab$md5,s$sra_url==lab$archive,
            s$start==b$start,s$end==b$end,s$reference==reference,s$program==scanner)
  files <- c("raw_1.fq","raw_2.fq","raw.probe")
  paths <- file.path(folder,files)
  actual <- vapply(paths,file_sha,"",USE.NAMES=FALSE)
  if (!all(unlist(info$products[files])==actual)) stop(folder," input digest mismatch")
  data.frame(run=b$run,block=b$block,file=files,bytes=file.size(paths),sha256=actual)
}
inputs <- bind_rows(lapply(seq_len(nrow(blocks)),validate_range))
write_precise(inputs,file.path(tables,"gu_range_inputs.tsv"))
cat("Recorded",nrow(inputs),"partial inputs and confirmed their digests in",tables,"\n")
