# 44_valleys/section_44h_published_regions.R
# Do cortical region labels agree across deposits, and what do their edges include?
# Unit: Li et al. BED region, or one summit intersecting that region.
# Inputs: 46e public BEDs and supplements, 46g counts, 01b CpGs, 46a peaks.
# Outputs: 44_valleys/tables/li_{labels.tsv.gz,supplement_check.tsv,dmr_ends.tsv,
# reported_levels.tsv,weakest.tsv,levels.rds}
# Working directory: research/R
# Rscript 44_valleys/section_44h_published_regions.R

suppressPackageStartupMessages(library(dplyr))
source("shared/measurements.R")
source("shared/external_sites.R")
source("shared/precision.R")
input <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/ring_dna")
tables <- "44_valleys/tables"
sources <- "46_ring_dna/tables"
auto <- paste0("chr",1:19)
data.table::setDTthreads(2)
files <- data.frame(label=c("P39_cKO_hypo","P0_to_P39_up","P0_to_P39_down","P39_me3_gain",
     "P39_control_valley","P39_cKO_valley","P0_control_valley","P0_cKO_valley"),
  stem=c("MethylCseq_P39_Dnmt3aCKO_vs_Control_CG_DMR_delta0.3_cKO_hypo",
      "MethylCseq_P0_Control_vs_P39_Control_CG_DMR_delta0.3_P0_Control_hypo",
      "MethylCseq_P0_Control_vs_P39_Control_CG_DMR_delta0.3_P39_Control_hypo",
      "ChIPseq_differential_H3K27me3_P39_Dnmt3aCKO_vs_P39_Control_up",
      "MethylCseq_P39_Control_DMVs","MethylCseq_P39_Dnmt3aCKO_DMVs",
      "MethylCseq_P0_Control_DMVs","MethylCseq_P0_Dnmt3aCKO_DMVs"),
  supplement=c(3,3,3,7,10,10,10,10),sheet=c(2,3,4,2,2,3,4,5))
bed_receipt <- read.delim(file.path(sources,"li_regions_bed.tsv"))
book_receipt <- read.delim(file.path(sources,"external_files.tsv"))
labels <- readRDS(file.path(sources,"peaks.rds")) %>% select(panel,row,chrom,center)
positions <- setNames(lapply(auto,function(chr) read_sites(chr)$pos),auto)

# 1. Check coordinate identity before using the BED intervals. Some
# source labels differ even where all endpoints coincide.
read_release <- function(info) {
  bed <- paste0("GSE141587_",info$stem,".bed.gz")
  book <- paste0("elife-66909-supp",info$supplement,".xlsx")
  stopifnot(digest::digest(file=file.path(input,bed),algo="sha256")==bed_receipt$sha256[match(bed,bed_receipt$file)],
    digest::digest(file=file.path(input,book),algo="sha256")==book_receipt$sha256[match(book,book_receipt$file)])
  fields <- c("chrom","start","end","name")
  x <- data.table::fread(file.path(input,bed),sep="\t",header=FALSE,select=1:4,col.names=fields,data.table=FALSE)
  sheets <- readxl::excel_sheets(file.path(input,book))
  y <- as.data.frame(readxl::read_excel(file.path(input,book),sheet=info$sheet,
       range=readxl::cell_cols("A:D"),.name_repair="minimal",trim_ws=FALSE))
  names(y) <- fields
  key <- function(z) paste(z$chrom,z$start,z$end,sep="_")
  row <- match(key(y),key(x))
  stopifnot(all(x$end>x$start & x$start>=0),nrow(y)==nrow(x),
            !anyNA(row),!anyDuplicated(row),!anyDuplicated(key(x)))
  autosomal <- filter(x,chrom %in% auto)
  checks <- data.frame(label=info$label,GEO=bed,publication=book,sheet=sheets[info$sheet],
      identical_coordinates=length(row),original=nrow(x),autosomes=nrow(autosomal),
      names_equal=sum(x$name[row]==y$name,na.rm=TRUE))
  list(bed=autosomal,qc=checks)
}
endpoint <- function(p,ref,label,chr,edge) {
  k <- findInterval(p,ref)
  distance <- p-ref[pmax(1L,k)]
  inside <- k>=1L & distance %in% c(0L,1L)
  data.frame(label,chrom=chr,end=edge,n=length(p),matched=sum(inside),
             forward=sum(inside & distance==0L),reverse=sum(inside & distance==1L))
}
audit <- ends <- list()
for (i in seq_len(nrow(files))) {
  name <- files$label[i]
  release <- read_release(files[i, ])
  x <- release$bed
  audit[[name]] <- release$qc
  if (files$supplement[i]==3L) for (chr in auto) {
    selected <- x[x$chrom==chr, ]
    ends[[paste(name,chr)]] <- rbind(endpoint(selected$start,positions[[chr]],name,chr,"first"),
                            endpoint(selected$end-1L,positions[[chr]],name,chr,"last"))
  }
  labels[[name]] <- overlaps_bed(around_center(labels,0L),x)
  labels[[paste0(name,"_401")]] <- overlaps_bed(around_center(labels,200L),x)
  if (name=="P39_cKO_hypo") dmr <- x
  cat(name,nrow(x),"autosomal intervals,",sum(labels[[name]]),"summits inside\n")
}
write_precise(bind_rows(audit),file.path(tables,"li_supplement_check.tsv"))
write_precise(bind_rows(ends),file.path(tables,"li_dmr_ends.tsv"))
write_precise(labels,file.path(tables,"li_labels.tsv.gz"))

# 2. The author fields are resistant fractions. Include a C at start−1
# when the first annotated base is its partner G. Counts already combine
# both strands, which can move a boundary measurement relative to the BED.
reported <- stringr::str_split_fixed(dmr$name,"\\|",4L)
dmr$author_wt <- as.numeric(reported[,4])
dmr$author_mut <- as.numeric(reported[,3])
stopifnot(all(dmr$author_wt-dmr$author_mut>=.298))
samples <- read.delim(file.path(sources,"li_counts.tsv"))$gsm[1:4]
recalculate <- function(chr) {
  x <- dmr[dmr$chrom==chr,c("chrom","start","end","author_wt","author_mut")]
  boundaries <- site_bounds(positions[[chr]],x$start-1L,x$end)
  by_pool <- lapply(samples,function(id) readRDS(file.path("46_ring_dna/li",id,paste0(chr,".rds"))))
  fraction <- function(i) {
    pooled <- by_pool[[i]] + by_pool[[i+1L]]
    n <- site_sum(pooled[,"coverage"],boundaries)
    stopifnot(all(n>0))
    site_sum(pooled[,"modified"],boundaries) / n
  }
  x$recalc_wt <- fraction(1L)
  x$recalc_mut <- fraction(3L)
  x$cg <- boundaries$n
  x
}
levels <- bind_rows(lapply(sort(auto,method="radix"),recalculate)) %>%
  mutate(author_delta=author_mut-author_wt,recalc_delta=recalc_mut-recalc_wt)
saveRDS(levels,file.path(tables,"li_levels.rds"))
summary <- bind_rows(lapply(c("wt","mut","delta"),function(key) {
  author <- levels[[paste0("author_",key)]]
  value <- levels[[paste0("recalc_",key)]]
  error <- abs(author-value)
  data.frame(level=key,n=length(value),mean_source=mean(author),mean_both_strands=mean(value),
             pearson=cor(author,value),abs_median=median(error),abs_99=unname(quantile(error,.99)),
             above_05=sum(error>.05),above_10=sum(error>.10),min_recalc=min(value),max_recalc=max(value))
}))
print(summary)
write_precise(summary,file.path(tables,"li_reported_levels.tsv"))
write_precise(head(arrange(levels,desc(recalc_delta)),50L),file.path(tables,"li_weakest.tsv"))
cat("Saved publication and pooled-count comparisons in",tables,"\n")
