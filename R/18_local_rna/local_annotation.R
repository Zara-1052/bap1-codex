# 18_local_rna/local_annotation.R
# Parse M10 and M25 coordinates for local features and splice endpoints.
# Entry point   Rscript 18_local_rna/section_18c_local_annotation.R

# Return a requested GTF field, allowing missing transcript IDs on gene rows.
# Exon numbers occur as unquoted integers in both releases.
attribute_gtf <- function(info,key) {
  found <- stringr::str_match(info,paste0("\\b",key,' "?([^";]+)"?;'))
  found[,2]
}
gtf_paths <- c(M25 = "/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz",
               M10 = "/data2/rs_256/rnaseq/mouse/gencode.vM10.annotation.gtf")

# Read each file in chunks. For summits, retain local annotations but use
# exons from the whole chromosome to find the next exon in each transcript.
# For the later candidate check, retain all models for genes touching sites.
local_models <- function(path,sites,genes = NULL) {
  neighborhoods <- GRanges(sites$chrom,IRanges(sites$center-5000L+1L,sites$center+5000L))
  source <- if (endsWith(path,".gz")) gzfile(path,"rt") else file(path,"rt")
  on.exit(close(source))
  annotations <- exons <- list()
  repeat {
    lines <- readLines(source,n = 100000L)
    if (!length(lines)) break
    keep <- grepl("^[^#\\t]+\\t[^\\t]+\\t(gene|transcript|exon)\\t",lines,perl = TRUE)
    if (!any(keep)) next
    chunk <- data.table::fread(text = paste(lines[keep],collapse = "\n"),header = FALSE,sep = "\t",
      quote = "",data.table = FALSE,nThread = 1,
      col.names = c("chrom","source","kind","start","end","score","strand","frame","info"))
    chunk <- chunk[chunk$chrom %in% sites$chrom, ]
    if (!nrow(chunk)) next
    if (!is.null(genes)) {
      gene_ids <- stringr::str_match(chunk$info,'^gene_id "([^"]+)";')[,2]
      chunk <- chunk[gene_ids %in% genes, ]
      if (!nrow(chunk)) next
    }
    chunk$start <- chunk$start-1L
    chunk$transcript_id <- attribute_gtf(chunk$info,"transcript_id")
    e <- chunk[chunk$kind == "exon",c("chrom","strand","transcript_id","start","end")]
    stopifnot(!anyNA(e$transcript_id))
    exons[[length(exons)+1L]] <- e
    if (is.null(genes)) {
      spans <- GRanges(chunk$chrom,IRanges(chunk$start+1L,chunk$end))
      chunk <- chunk[overlapsAny(spans,neighborhoods), ]
      if (!nrow(chunk)) next
    }
    here <- chunk %>% transmute(chrom,kind,start,end,strand,
      gene_id = attribute_gtf(info,"gene_id"),gene_name = attribute_gtf(info,"gene_name"),
      transcript_id,exon_number = as.integer(attribute_gtf(info,"exon_number")),
      gene_type = coalesce(attribute_gtf(info,"gene_type"),attribute_gtf(info,"gene_biotype")),
      quoted_number = stringr::str_match(info,'\\bexon_number "([0-9]+)";')[,2])
    bad <- which(here$kind == "exon" & is.na(here$exon_number))
    if (length(bad)) {print(here[bad[1], ]);stop("Unparsed exon number")}
    annotations[[length(annotations)+1L]] <- here
  }
  list(annotation = bind_rows(annotations),exons = bind_rows(exons))
}

# Adjacent exons in genomic order define half-open introns. Match either
# endpoint within 5 kb, inclusive, even if the other is outside the region.
model_junctions <- function(exons,sites = NULL) {
  x <- exons %>% distinct() %>% arrange(chrom,strand,transcript_id,start,end)
  i <- seq_len(nrow(x)-1L)
  use <- x$chrom[i] == x$chrom[i+1L] & x$strand[i] == x$strand[i+1L] &
    x$transcript_id[i] == x$transcript_id[i+1L] & x$end[i] < x$start[i+1L]
  i <- i[use]
  introns <- unique(data.frame(chrom = x$chrom[i],strand = x$strand[i],left = x$end[i],right = x$start[i+1L]))
  if (!is.null(sites)) {
    span <- GRanges(sites$chrom,IRanges(sites$center-5000L+1L,sites$center+5000L+1L))
    at_center <- function(pos) overlapsAny(GRanges(introns$chrom,IRanges(pos+1L,width = 1L)),span)
    introns <- introns[at_center(introns$left) | at_center(introns$right), ]
  }
  arrange(introns,chrom,strand,left,right)
}

# Count genes separately on the two strands. A transcript that intersects
# the 4 kb neighborhood may have a much more distant start.
summit_context <- function(sites,annotation) {
  features <- split(annotation,annotation$chrom)
  one <- function(i) {
    center <- sites$center[i]
    a <- features[[sites$chrom[i]]]
    a <- a[a$start < center+2000 & a$end > center-2000, ]
    core <- a[a$start < center+500 & a$end > center-500, ]
    fields <- list(site_id = sites$site_id[i])
    for (strand in c("+","-")) {
      g <- core[core$kind == "gene" & core$strand == strand, ]
      whole <- g[g$start <= center-500 & g$end >= center+500, ]
      e <- core[core$kind == "exon" & core$strand == strand, ]
      outer <- a[a$kind == "gene" & a$strand == strand, ]
      tx <- a[a$kind == "transcript" & a$strand == strand, ]
      tss <- if (strand == "+") tx$start else tx$end-1L
      stats <- list(n_gene = length(unique(g$gene_id)),genes = paste(sort(unique(g$gene_name),method = "radix"),collapse = ","),
                    n_gene_full = length(unique(whole$gene_id)),n_gene_2kb = length(unique(outer$gene_id)),
                    n_exon = nrow(e),n_first = sum(e$exon_number == 1L,na.rm = TRUE),
                    tss = if (length(tss)) min(abs(tss-center)) else NA_integer_)
      names(stats) <- paste0(names(stats),if (strand == "+") "_plus" else "_minus")
      fields <- c(fields,stats)
    }
    fields
  }
  bind_rows(lapply(seq_len(nrow(sites)),one)) %>%
    mutate(core_context = case_when(n_gene_plus > 0 & n_gene_minus > 0 ~ "both",
                                    n_gene_plus > 0 ~ "plus",n_gene_minus > 0 ~ "minus",TRUE ~ "none"),
           intronic_no_exon = ((n_gene_full_plus == 1 & n_gene_minus == 0) |
                              (n_gene_full_minus == 1 & n_gene_plus == 0)) & n_exon_plus+n_exon_minus == 0,
           intergenic_2kb = n_gene_2kb_plus+n_gene_2kb_minus == 0)
}
