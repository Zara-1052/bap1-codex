# 55_regulatory/section_55d_neighborhoods.R
# Which windows share one coding gene or a measured nuclear neighborhood?
# Unit: one 500 bp window from the 45ae panel and its containing 200 kb bin.
# Inputs: 03a genes, 45ae panel, three normal granule profiles from Takei.
# Outputs: 55_regulatory/tables/neighborhoods.rds and imaging_inputs.tsv
# Working directory: research/R
# Rscript 55_regulatory/section_55d_neighborhoods.R

suppressPackageStartupMessages(library(dplyr))
source("55_regulatory/normal_profiles.R")
tables <- Sys.getenv("BAP1_GEO_TABLES","55_regulatory/tables")
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
takei <- Sys.getenv("BAP1_TAKEI","29_takei/tables")
genes_file <- "03_regions/tables/genes.tsv.gz"
features <- c("n_rad_score","n_per_dist(um)","LaminB1","H2AK119u1","RING1B","H3K27me3","H3K4me3")
studies <- c("both_replicates","replicate_1","replicate_2")
data.table::setDTthreads(1L)
windows <- regulatory_grid()
genes <- data.table::fread(genes_file,data.table=FALSE)

# 1. Assign a gene only after counting all overlaps with coding genes.
# A second, partial overlap disqualifies even a completely contained hit.
# Both sources are zero-based, half-open. as_bed_ranges adds 1 to starts.
coding <- filter(genes,gene_type=="protein_coding")
region <- windows %>% select(site,chrom,start) %>% mutate(end=start+500L,
            region200=start %/% 200000L*200000L,block=match(chrom,autosomes)*1e9+region200)
stopifnot(all(region$end<=region$region200+200000L))
hit <- GenomicRanges::findOverlaps(as_bed_ranges(region),as_bed_ranges(coding),ignore.strand=TRUE)
i <- S4Vectors::queryHits(hit)
j <- S4Vectors::subjectHits(hit)
region$overlaps <- tabulate(i,nbins=nrow(region))
inside <- region$start[i]>=coding$start[j] & region$end[i]<=coding$end[j]
unique_body <- inside & region$overlaps[i]==1L
region$gene <- NA_character_
region$gene[i[unique_body]] <- coding$gene_id[j[unique_body]]
print(count(region,overlaps,assigned=!is.na(gene)))
print(head(filter(region,overlaps>1)))

# 2. Keep measurements on their original 200 kb grid. A complete
# profile has all seven features and positive spot support. The two
# individual replicate summaries remain separate from the pooled value.
info <- list()
for (k in seq_along(studies)) {
  name <- studies[k]
  path <- file.path(takei,paste0(name,".rds"))
  fields <- c("chrom","start","end","cell_type","complete","spots",features)
  if (file.exists(path)) {
    x <- readRDS(path)[fields]
  } else {
    path <- file.path(takei,paste0(name,".parquet"))
    x <- read_parquet(path,fields)
  }
  granule <- x[x$cell_type=="Granule" & x$chrom %in% autosomes & x$complete, ]
  stopifnot(!anyDuplicated(granule[c("chrom","start")]),min(granule$spots)>0,
            all(granule$start%%200000==0),all(granule$end-granule$start==200000))
  # Use the exact numeric bin ID. Converting the same start stored as
  # integer and double to text can produce 5000000 and 5e+06.
  bin <- match(granule$chrom,autosomes)*1e9+granule$start
  index <- match(region$block,bin)
  covered <- which(!is.na(index))
  stopifnot(all(region$chrom[covered]==granule$chrom[index[covered]]),
            all(region$region200[covered]==granule$start[index[covered]]))
  values <- granule[index,features]
  ok <- complete.cases(values)
  region[paste0("R",k-1L,"_",features)] <- values
  info[[name]] <- data.frame(name,n=nrow(granule),complete=sum(ok),
       sha256=digest::digest(file=path,algo="sha256"),min_spots=min(granule$spots),max_spots=max(granule$spots))
  cat(name,sum(!ok),"windows without a complete profile\n")
}
print(bind_rows(info))
saveRDS(region,file.path(tables,"neighborhoods.rds"))
write_precise(bind_rows(info),file.path(tables,"imaging_inputs.tsv"))
cat("Saved gene, bin and reference assignments in",tables,"\n")
