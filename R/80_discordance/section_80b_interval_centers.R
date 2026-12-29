# 80_discordance/section_80b_interval_centers.R
# At which regulatory positions can we compare CG, CAC and chromatin?
# Unit: one control H3K27ac interval, developmental tile or RING1B summit.
# Inputs: 03 masks and gene positions, 22g element definitions, 44l RING1B,
# 45l candidate windows and the two original control BED files.
# Outputs: 80_discordance/tables/{mask.tsv.gz,regions.rds,ATAC_choices.tsv.gz,
# region_identity.tsv,band_limits.tsv}
# Working directory: research/R
# Rscript 80_discordance/section_80b_interval_centers.R

suppressPackageStartupMessages(library(dplyr))
source("80_discordance/intervals.R")
source("shared/precision.R")
source("shared/external_sites.R")
tables <- discord_tables
dir.create(tables,showWarnings=FALSE,recursive=TRUE)
lab <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2")
peaks <- file.path(lab,"subtracted_bedfiles/consensus/Epi")
mariner <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
marks <- external_landmarks(mariner)
genes <- data.table::fread("03_regions/tables/genes.tsv.gz",data.table=FALSE)
lengths <- mm10_lengths()
data.table::setDTthreads(1L)
bed <- function(path) data.table::fread(path,header=FALSE,select=1:3,
       col.names=c("chrom","start","end"),data.table=FALSE)

# 1. Begin with the full acetylation peak. If there are one or
# more control ATAC midpoints inside it, use the nearest one.
# Ties use the lower coordinate. Outside the peak never qualifies.
active <- bed(file.path(peaks,"K27ac_ctrl.bed")) %>% filter(chrom %in% autosomes) %>%
   mutate(id=paste0(chrom,":",start,"-",end),midpoint=(start+end)%/%2L,
          n_atac=0L,center=midpoint,panel="element",ref=row_number()-1L)
atac <- bed(file.path(peaks,"ATAC_ctrl.bed")) %>% mutate(midpoint=(start+end)%/%2L)
earlier <- read.delim("22_ubiquitin/tables/ac_elements.tsv")
stopifnot(!anyDuplicated(active$id),identical(active$id,earlier$id))
assignments <- list()
for (chr in autosomes) {
  i <- which(active$chrom==chr)
  p <- active[i, ]
  mid <- sort(atac$midpoint[atac$chrom==chr])
  left <- findInterval(p$start,mid,left.open=TRUE)
  right <- findInterval(p$end,mid,left.open=TRUE)
  active$n_atac[i] <- right-left
  choices <- lapply(which(right>left),function(j) {
    candidates <- mid[(left[j]+1L):right[j]]
    d <- abs(candidates-p$midpoint[j])
    data.frame(id=p$id[j],atac=candidates,distance=d,tied=sum(d==min(d)),
               chosen=seq_along(candidates)==which.min(d))
  })
  loc <- bind_rows(choices)
  chosen <- filter(loc,chosen)
  active$center[i[right>left]] <- chosen$atac
  assignments[[chr]] <- loc
}
print(head(active))
print(table(available=active$n_atac>0L,recentered=active$center!=active$midpoint))
write_precise(bind_rows(assignments),file.path(tables,"ATAC_choices.tsv.gz"))

# 2. The other two panels already have defined centers. A summit
# can recur under several control assignments, but contributes one
# recording location. The window and element IDs are zero-based.
windows <- readRDS("45_acquisition/tables/windows.rds") %>%
   transmute(chrom,start,end,center,n,panel="window",ref=row_number()-1L,id=paste0("W",ref))
ring <- readRDS("44_valleys/tables/chromatin_per_peak.rds") %>%
   distinct(row,center,chrom,group) %>% transmute(chrom,start=center-200L,end=center+201L,
               center,panel="ring",ref=row,id=paste0("R",ref))
stopifnot(!anyDuplicated(ring$ref),all(windows$end-windows$start==500L))
regions <- bind_rows(active,windows,ring) %>% mutate(row=row_number()-1L,
                chr_n=as.integer(sub("chr","",chrom)),width=end-start)
stopifnot(!anyDuplicated(regions$id),all(regions$start<=regions$center & regions$center<regions$end),
          all(regions$center>=25000L & regions$center+25000L<=lengths[regions$chrom]))

# 3. Keep three exclusion tests. For a broad peak spanning outside
# the centered interval, use the entire union in the wider two.
# The extended chr8 interval is an additional exclusion in this study.
gaps <- bed(file.path(lab,"mm10_gaps.bed"))
extra <- data.frame(chrom="chr8",start=30000000L,end=72000000L)
mask <- bind_rows(marks$cre,marks$artifact,gaps,extra)
write_precise(mask,file.path(tables,"mask.tsv.gz"))
clear <- function(radius) {
  interval <- transmute(regions,chrom,start=pmin(start,center-radius),end=pmax(end,center+radius))
  !overlaps_bed(interval,mask)
}
regions$full_clean <- !overlaps_bed(regions,mask)
regions$clean <- clear(12500L)
regions$far_clean <- clear(25000L)

# 4. The promoter and island indicators refer to the center.
# Active density counts any overlapping H3K27ac interval, including
# the parent itself for the element panel.
tss <- genes %>% filter(gene_type=="protein_coding") %>% transmute(chrom,start=tss-2000L,end=tss+2001L)
point <- around_center(regions,0L)
regions$prom <- overlaps_bed(point,tss)
regions$island <- overlaps_bed(point,marks$cgi)
regions$distal <- !regions$prom & !regions$island
bins <- transmute(regions,chrom,start=center-12500L,end=center+12500L)
regions$active25 <- GenomicRanges::countOverlaps(as_bed_ranges(bins),as_bed_ranges(active),ignore.strand=TRUE)
support <- regions %>% group_by(panel) %>% summarise(sites=n(),
     across(c(full_clean,clean,far_clean,prom,island,distal),sum),.groups="drop")
print(support)
bounds <- bind_rows(lapply(names(discord_zones),function(zone)
   data.frame(zone,as.data.frame(discord_arms(regions[1, ],zone)))))
print(bounds)
saveRDS(as.data.frame(regions),file.path(tables,"regions.rds"))
write_precise(support,file.path(tables,"region_identity.tsv"))
write_precise(bounds,file.path(tables,"band_limits.tsv"))
cat(nrow(regions),"region identifiers in",tables,"\n")
