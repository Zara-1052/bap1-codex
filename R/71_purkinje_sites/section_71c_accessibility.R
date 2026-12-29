# 71_purkinje_sites/section_71c_accessibility.R
# Which regulatory loci open in developing Purkinje cells?
# Unit: an overlap center or one existing anchor from a second panel.
# Inputs: two broadPeak files per age from 41a, Frank anchors from 41e,
# 37m1 timing groups, 03a genes, masks, islands and adult ATAC sites.
# Outputs: 71_purkinje_sites/tables/{elements,peak_intersections,
# anchor_decisions,anchor_sources}.tsv.gz and peak_support.tsv
# Working directory: research/R
# Rscript 71_purkinje_sites/section_71c_accessibility.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("shared/geo_records.R")
source("shared/external_sites.R")
tables <- "71_purkinje_sites/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
auto <- paste0("chr",1:19)
input <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/development/purkinje")
landmarks <- external_landmarks(file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c"))
manifest <- read.delim("41_development/tables/purkinje_files.tsv")
broad <- 2000L
core <- 200L
data.table::setDTthreads(1L)

# 1. Every adult peak pair defines its own intersection. Keep
# multiple pairs involving one broad peak. Width here is the width
# of the overlap, not either original peak. All positions are BED.
load_rep <- function(age,replicate) {
  tag <- c(pc0="P0",pc7="P7",pc56="Adult")[age]
  index <- grep(paste0(tag,".*Rep",replicate,".*[.]broadPeak$"),manifest$file)
  stopifnot(length(index)==1L)
  path <- file.path(input,manifest$file[index])
  stopifnot(file_sha(path)==manifest$sha256[index])
  original <- data.table::fread(path,header=FALSE,select=1:3,data.table=FALSE,
                       col.names=c("chrom","start","end"))
  stopifnot(all(original$end>original$start))
  original %>% mutate(row=row_number()) %>% filter(chrom %in% auto)
}
peaks <- list(pc56=lapply(1:2,function(i) load_rep("pc56",i)),
              pc0=lapply(1:2,function(i) load_rep("pc0",i)),
              pc7=lapply(1:2,function(i) load_rep("pc7",i)))
intersect_peaks <- function(pair,age) {
  hits <- GenomicRanges::findOverlaps(as_bed_ranges(pair[[1]]),as_bed_ranges(pair[[2]]),
                                      ignore.strand=TRUE)
  a <- pair[[1]][S4Vectors::queryHits(hits), ]
  b <- pair[[2]][S4Vectors::subjectHits(hits), ]
  overlap <- data.frame(source=age,chrom=a$chrom,rep1=a$row,rep2=b$row,
       left1=a$start,right1=a$end,left2=b$start,right2=b$end,
       start=pmax(a$start,b$start),end=pmin(a$end,b$end)) %>%
     mutate(width=end-start,center=(start+end-1L) %/% 2L)
  stopifnot(all(overlap$width>0),!anyDuplicated(overlap[c("chrom","center")]))
  bind_cols(overlap,artifact_overlap(overlap,landmarks))
}
adult <- intersect_peaks(peaks$pc56,"pc56")
print(head(adult,3))
newborn <- intersect_peaks(peaks$pc0,"pc0")
intersections <- bind_rows(adult,newborn)
write_precise(intersections,file.path(tables,"peak_intersections.tsv.gz"))
pc <- intersections %>% filter(clean) %>% transmute(source,chrom,center,width,category="candidate")

# 2. Ask about Purkinje history at three independent sets of
# positions without shifting the centers. The lab ATAC labels already
# depend on genotype. The two normal development panels do not.
frank <- readRDS("41_development/tables/frank/anchors.rds") %>%
  as.data.frame() %>% mutate(source_row=row_number()) %>%
  filter(distal,clean,ac_class %in% c("Early","Late")) %>%
  transmute(source="frank",chrom,center,category=tolower(ac_class),source_row)
granule <- readRDS("37_nuclear/tables/lineage_timing_groups.rds") %>%
  as.data.frame() %>% filter(score=="timing",stratified_by=="ctrl8",group!=0L) %>%
  transmute(source="gc",chrom,center,category=ifelse(group==1L,"late","early"),
            source_row=source_index)
atac <- data.table::fread("03_regions/tables/atac.tsv.gz",data.table=FALSE) %>%
  filter(clean,valid_summit) %>% transmute(source="atac",chrom,center,width,category=direction,source_row)
anchors <- bind_rows(pc,frank,granule,atac)
# Remove an anchor if any of the 4,001 bases intersects a blacklist,
# even if the intersection that nominated this anchor passed.
anchors <- bind_cols(anchors,artifact_overlap(around_center(anchors,broad),landmarks))
print(table(anchors$source,anchors$clean))
write_precise(anchors,file.path(tables,"anchor_sources.tsv.gz"))
candidates <- filter(anchors,clean) %>% select(-source_row)

# 3. Classify each base according to how many replicates at each
# age cover the base. P7 supplies an intermediate observation only.
point <- around_center(candidates,0L)
for (age in names(peaks)) {
  a <- overlaps_bed(point,peaks[[age]][[1]])
  b <- overlaps_bed(point,peaks[[age]][[2]])
  candidates[[age]] <- as.integer(a)+as.integer(b)
}
stopifnot(all(candidates$pc56[candidates$source=="pc56"]==2L),
          all(candidates$pc0[candidates$source=="pc0"]==2L))
genes <- data.table::fread("03_regions/tables/genes.tsv.gz",data.table=FALSE)
starts <- transmute(genes,chrom,start=tss,end=tss+1L)
islands <- overlaps_bed(around_center(candidates,core),landmarks$cgi)
near_start <- overlaps_bed(around_center(candidates,broad),starts)
decisions <- candidates %>% mutate(cgi=islands,distal=!cgi & !near_start,
    pc_hist=case_when(pc0==0L & pc56==2L~"late",pc0==2L & pc56==0L~"early",
                      pc0==2L & pc56==2L~"both",pc0==0L & pc56==0L~"neither",TRUE~"mixed"),
    keep=source!="pc0" | pc_hist=="early")
print(table(decisions$source,decisions$pc_hist))
write_precise(decisions,file.path(tables,"anchor_decisions.tsv.gz"))

# 4. Retain the adult definition wherever adult replicates agree.
# P0 supplies only exclusive early positions. Compare distances to
# the nearest retained center within the same source and chromosome.
elements <- decisions %>% filter(keep) %>% select(-keep) %>%
   mutate(category=ifelse(startsWith(source,"pc"),pc_hist,category),
          source=ifelse(startsWith(source,"pc"),"pc",source)) %>%
   arrange(source,chrom,center,.locale="C") %>% group_by(source,chrom) %>%
   mutate(isolated=coalesce(center-lag(center)>2*broad,TRUE) &
                   coalesce(lead(center)-center>2*broad,TRUE)) %>% ungroup()
stopifnot(!anyDuplicated(elements[c("source","chrom","center")]))
support <- elements %>% count(source,category,pc_hist,pc7,name="sites")
print(filter(support,source=="pc"))
write_precise(elements,file.path(tables,"elements.tsv.gz"))
write_precise(support,file.path(tables,"peak_support.tsv"))
cat(nrow(elements),"anchors with history and isolation in",tables,"\n")
