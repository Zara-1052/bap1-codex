# 15_cell_identity/section_15h_eomes_reads.R
# Does the Eomes signal include coding and splice evidence on the sense strand?
# Unit    One annotated interval or splice per adult RNA fragment
# Inputs  M10/M25 GTFs, 10a metadata, 10e size factors, 12d counts, BAMs, 24 quant.sf
# Outputs 15_cell_identity/tables/{annotation,isoform_estimates,adult_features,
#         adult_junctions,feature_effects}.tsv
# From research/R in cleave run   Rscript 15_cell_identity/section_15h_eomes_reads.R

suppressPackageStartupMessages({library(Rsamtools);library(cigarillo);library(dplyr)})
source("12_splicing/read_blocks.R")
source("15_cell_identity/atlas_models.R")
rna <- "10_rna/tables"
lab <- "/data2/rs_256/rnaseq/mouse"
files <- c(M10 = file.path(lab,"gencode.vM10.annotation.gtf"),
           M25 = "/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz")
quant <- "/data2/codex/work/retained/rna/public_salmon"
out <- "15_cell_identity/tables"
chromosome <- "chr9"
left <- 118478211L
right <- 118486132L
write_tsv <- function(x,label) {
  readr::write_tsv(x,file.path(out,paste0(label,".tsv")),na = "",num_threads = 1)
  cat(label,nrow(x),"rows\n")
}

# 15h.1  Compare every annotated interval overlapping the gene
# Extract the exact half-open span under both annotations. Keep the
# overlapping opposite-strand transcript as a separate feature.
local_features <- function(path,version) {
  stream <- if (endsWith(path,".gz")) gzfile(path,"rt") else file(path,"rt")
  on.exit(close(stream))
  lines <- list()
  repeat {
    rows <- readLines(stream,n = 50000L)
    if (!length(rows)) break
    selected <- startsWith(rows,paste0(chromosome,"\t"))
    if (!any(selected)) next
    portion <- data.table::fread(text = paste0(paste(rows[selected],collapse = "\n"),"\n"),
          header = FALSE,sep = "\t",quote = "",data.table = FALSE,nThread = 1,
          col.names = c("chrom","source","kind","begin","end","score","strand","phase","attributes"))
    lines[[length(lines)+1L]] <- filter(portion,begin-1L < right, end > left)
  }
  region <- bind_rows(lines)
  attribute <- function(name) {
    text <- sub(paste0(".*\\b",name,' "([^"]+)".*'),"\\1",region$attributes,perl = TRUE)
    text[text == region$attributes] <- NA_character_
    text
  }
  transmute(region,version,kind,chrom,start = begin-1L,end,strand,
            gene = attribute("gene_name"),tid = attribute("transcript_id"),ttype = attribute("transcript_type"))
}
annotation <- bind_rows(lapply(names(files),function(name) local_features(files[[name]],name)))
write_tsv(annotation,"annotation")
print(filter(annotation,kind == "gene"))
gene <- filter(annotation,gene == "Eomes") %>% select(-version) %>% distinct()
stopifnot(setequal(annotation$gene,c("Eomes","Gm33460")),all(gene$strand == "+"),
          2*nrow(gene) == sum(annotation$gene == "Eomes"))
complete <- intersect(gene$tid[gene$kind == "start_codon"],gene$tid[gene$kind == "stop_codon"])
missing_start <- setdiff(na.omit(unique(gene$tid)),complete)
print(gene %>% filter(kind == "CDS") %>% group_by(tid) %>%
        summarise(coding_bp = sum(end-start),has_start_stop = first(tid) %in% complete))

# 15h.2  Adjacent exon pairs define six splice junctions
# The two terminal junctions belong to transcripts with an annotated start
# and stop. A single short read cannot phase the entire transcript.
pairs <- filter(gene,kind == "exon") %>% arrange(tid,start) %>% group_by(tid) %>%
  transmute(intron_start = end,intron_end = lead(start)) %>% filter(!is.na(intron_end)) %>% ungroup()
junctions <- pairs %>% group_by(intron_start,intron_end) %>%
  summarise(transcripts = paste(sort(unique(tid),method = "radix"),collapse = ","),
            all_complete = all(tid %in% complete),.groups = "drop")
stopifnot(length(complete) == 2L,nrow(junctions) == 6L,
          all(tail(junctions$all_complete,2)),n_distinct(tail(junctions$intron_start,2)) == 1L)
print(junctions)

# 15h.3  Sum Salmon abundance separately for complete and incomplete annotations
metadata <- read.delim(file.path(rna,"public_rnaseq_biology.tsv"))
metadata$stratum <- adult_sample_strata(metadata)
isoforms <- bind_rows(lapply(seq_len(nrow(metadata)),function(i) {
  m <- metadata[i, ]
  x <- data.table::fread(file.path(quant,m$accession,"quant.sf"),data.table = FALSE,nThread = 1)
  x <- filter(x,Name %in% gene$tid)
  stopifnot(nrow(x) == 3L)
  mutate(x,sample = m$public_name, complete = Name %in% complete,stage = m$stage,condition = m$condition)
}))
write_tsv(isoforms,"isoform_estimates")
fits <- list()
for (age in c("adult","p12")) {
  m <- filter(metadata,stage == age)
  for (label in c("complete","incomplete")) {
    use <- isoforms$complete == (label == "complete")
    values <- as.numeric(tapply(isoforms$TPM[use],isoforms$sample[use],sum)[m$public_name])
    fits[[length(fits)+1L]] <- data.frame(stage = age,feature = paste0("Salmon_TPM_",label),
          ctrl = sum(values[m$condition == "ctrl"]),mut = sum(values[m$condition == "mut"]),
          score_model(log2(.1 + values),m))
  }
}

# 15h.4  Count primary fragments touching specific parts of the gene
# Exclude a read with no aligned base in the body. The opposite strand is
# counted separately. Each feature counts a query name once, even when both
# mates touch it. Counts across different features can overlap.
adult <- filter(metadata,stage == "adult")
factors <- read.delim(file.path(rna,"adult_te_size_factors.tsv"))
size <- factors$size_factor[match(adult$public_name,factors$sample)]
prior <- read.delim("12_splicing/tables/adult_targeted_gene_body_counts.tsv") %>% filter(gene_symbol == "Eomes")
feature_intervals <- function(kind_name) {
  x <- filter(gene,kind == kind_name,tid %in% complete)
  IRanges(x$start+1L,x$end)
}
key <- function(start,end) paste(start,end,sep = "_")
known <- with(junctions,key(intron_start,intron_end))
rows <- splice_counts <- list()
for (i in seq_len(nrow(adult))) {
  id <- adult$public_name[i]
  path <- file.path(lab,"aligned",paste0(id,"_Aligned.sortedByCoord.out.bam"))
  reads <- unique_primary_reads(path,chromosome,left,right)
  blocks <- cigar_blocks(reads)
  touched <- unique(blocks$read_index[queryHits(findOverlaps(blocks$ranges,IRanges(left+1L,right)))])
  first <- bitwAnd(reads$flag,64L) != 0L
  second <- bitwAnd(reads$flag,128L) != 0L
  reverse <- bitwAnd(reads$flag,16L) != 0L
  eligible <- touched[first[touched] != second[touched]]
  sense <- first == reverse
  opposite <- n_distinct(reads$qname[eligible[!sense[eligible]]])
  valid <- reads[eligible[sense[eligible]], ]
  matched <- cigar_blocks(valid)
  skip <- splice_events(valid)
  skip$key <- with(skip,key(intron_start,intron_end))
  count_feature <- function(intervals) {
    hits <- findOverlaps(matched$ranges,intervals)
    n_distinct(valid$qname[matched$read_index[queryHits(hits)]])
  }
  body <- n_distinct(valid$qname)
  outside <- count_feature(IRanges(left+1L,118485558L))
  spliced <- n_distinct(skip$qname)
  check <- prior[prior$sample == id, ]
  stopifnot(body == check$n_fragments_gene_body,opposite == check$n_antisense_fragments,
            spliced == check$n_spliced_fragments)
  measures <- data.frame(sample = id,condition = adult$condition[i],size_factor = size[i],
    sense = body,antisense = opposite,spliced,CDS = count_feature(feature_intervals("CDS")),
    start_codon = count_feature(feature_intervals("start_codon")),
    stop_codon = count_feature(feature_intervals("stop_codon")),
    last_junction = n_distinct(skip$qname[skip$key %in% tail(known,2L)]),
    before_incomplete_TSS = count_feature(IRanges(left+1L,118478860L)),
    opposite_Gm33460 = count_feature(IRanges(118485559L,right)),
    outside_antisense = outside,terminal_overlap_only = body - outside)
  star <- star_junctions(file.path(lab,"aligned",paste0(id,"_SJ.out.tab")),chromosome) %>%
    filter(intron_end > left,intron_start < right) %>%
    select(intron_start,intron_end,star_unique = unique_reads)
  observed <- skip %>% group_by(intron_start,intron_end) %>% summarise(n_frag = n_distinct(qname),.groups = "drop")
  keys <- c("intron_start","intron_end")
  compared <- full_join(select(junctions,-all_complete),observed,by = keys,relationship = "one-to-one") %>%
    full_join(star,by = keys,relationship = "one-to-one") %>%
    arrange(intron_start,intron_end) %>%
    mutate(n_frag = coalesce(n_frag,0L),star_unique = coalesce(star_unique,0L))
  splice_counts[[id]] <- data.frame(sample = id,condition = adult$condition[i],compared)
  for (j in seq_along(known)) measures[[paste0("J",j)]] <- n_distinct(skip$qname[skip$key == known[j]])
  rows[[id]] <- measures
}
counts <- bind_rows(rows)
write_tsv(counts,"adult_features")
write_tsv(bind_rows(splice_counts),"adult_junctions")

# 15h.5  A low count records limited evidence rather than a zero effect
# Require two fragments per animal on average before estimating a change.
for (name in names(counts)[-(1:3)]) {
  values <- counts[[name]]
  if (mean(values) < 2) next
  fits[[length(fits)+1L]] <- data.frame(stage = "adult",feature = name,
     ctrl = sum(values[adult$condition == "ctrl"]),mut = sum(values[adult$condition == "mut"]),
     score_model(log2(.5 + values/size),adult))
}
results <- bind_rows(fits)
print(results[c("stage","feature","ctrl","mut","delta","lo","hi")])
write_tsv(results,"feature_effects")
