# 47_progression/section_47a_reference_intervals.R
# Where can independent acetylation tracks measure a normal age trajectory?
# Unit: one coding gene, genomic neighborhood, summit or external element.
# Inputs: 03a genes, peaks and compartments, 19a longer genes, 41e and 42b sites.
# Outputs: 47_progression/tables/{grid_queries,exact_queries}.rds and query_counts.tsv.
# Working directory: research/R
# Rscript 47_progression/section_47a_reference_intervals.R

suppressPackageStartupMessages(library(dplyr))
source("shared/external_sites.R")
tables <- "47_progression/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
regions <- "03_regions/tables"
mariner <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
data.table::setDTthreads(2L)
read_regions <- function(name) data.table::fread(file.path(regions,paste0(name,".tsv.gz")),data.table=FALSE)
genes <- read_regions("genes")
long <- data.table::fread("19_long_genes/tables/genes.tsv.gz",data.table=FALSE)
landmarks <- external_landmarks(mariner)
sizes <- GenomeInfoDb::seqlengths(BSgenome.Mmusculus.UCSC.mm10::Mmusculus)
key <- c("chrom","start","end")

# 1. The shared 25 kb panel uses the coordinate intersection of the
# two Hi-C releases. Ordered labels reproduce the chromosomal merge.
shared <- inner_join(read_regions("P13_pc1")[key],read_regions("adult_pc1")[key],
                     by=key,relationship="one-to-one") %>% arrange(chrom,start,.locale="C") %>%
  mutate(panel="grid",id=paste(chrom,start,sep="_"))
stopifnot(all(shared$end-shared$start==25000L))
body <- transmute(genes,chrom,start,end,panel="genes",id=gene_id)
peak_windows <- function(mark) {
  read_regions(mark) %>% filter(valid_summit) %>%
    transmute(chrom,start=center-500L,end=center+501L,panel=mark,id=paste(mark,source_row,sep="_"))
}
peak_labels <- c("ring","ac","me3","atac","ub")
peaks <- setNames(lapply(peak_labels,peak_windows),peak_labels)
previous <- transmute(long,chrom,start,end,panel="previous",id=gid)
grid <- bind_rows(shared,body,bind_rows(peaks),previous)
stopifnot(!anyDuplicated(grid[c("panel","id")]))
print(count(grid,panel))
saveRDS(grid,file.path(tables,"grid_queries.rds"))

# 2. A second measurement compares the interior 60%, starts and adjacent
# sequence with the complete gene. Left and right use genome order on
# both strands. Remove only flanks that would cross a chromosome boundary.
trim <- (body$end-body$start)%/%5L
inner <- mutate(body,start=start+trim,end=end-trim,panel="inner")
promoter <- mutate(body,start=genes$tss-1000L,end=genes$tss+1001L,panel="tss")
left <- mutate(body,end=start-10000L,start=start-35000L,panel="left")
right <- mutate(body,start=end+10000L,end=end+35000L,panel="right")
external <- function(name,path) {
  x <- readRDS(path)
  data.frame(around_center(x,500L),panel=name,id=paste(name,seq_len(nrow(x))-1L,sep="_"))
}
lineage <- external("lineage","42_lineage/tables/anchors.rds")
frank <- external("frank","41_development/tables/frank/anchors.rds")
all <- bind_rows(body,inner,promoter,left,right,bind_rows(peaks[c("ring","atac","ac","ub","me3")]),
                 shared,lineage,frank)
ok <- with(all,start>=0 & end<=sizes[chrom] & end>start)
stopifnot(all(all$panel[!ok] %in% c("left","right")),!anyDuplicated(all[c("panel","id")]))
print(all[!ok, ] %>% head())
exact <- all[ok, ]
exact <- bind_cols(exact,artifact_overlap(exact,landmarks))
counts <- exact %>% group_by(panel) %>% summarise(total=n(),clean=sum(clean),.groups="drop")
print(counts)
saveRDS(exact,file.path(tables,"exact_queries.rds"))
data.table::fwrite(counts,file.path(tables,"query_counts.tsv"),sep="\t")
cat("Saved intervals for both public comparisons in",tables,"\n")
