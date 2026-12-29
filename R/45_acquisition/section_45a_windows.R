# 45_acquisition/section_45a_windows.R
# How does modification change genome-wide, without selecting peaks first?
# Unit: an occupied 500 bp tile and a DNA pool, before exclusions.
# Inputs: 01b/c raw CpG data, 03a peaks, 04a visibility, 44c low regions,
# GRCm38 BSgenome, gap BED and masks.
# Outputs: 45_acquisition/tiles/chr*.rds, tables/{libraries,tiles}.tsv.
# Working directory: research/R
# Rscript 45_acquisition/section_45a_windows.R

source("45_acquisition/tile_measurements.R")
source("shared/external_sites.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
tiles <- "45_acquisition/tiles"
for (folder in c(tables,tiles)) dir.create(folder,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
mariner <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
gap_file <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2/mm10_gaps.bed")
genome <- BSgenome.Mmusculus.UCSC.mm10::Mmusculus
autosomes <- paste0("chr",1:19)
marks <- c("ring","ub","atac","ac","me3")
peaks <- setNames(lapply(marks,function(mark)
  data.table::fread(file.path("03_regions/tables",paste0(mark,".tsv.gz")),data.table=FALSE)),marks)
exclusions <- external_landmarks(mariner)[c("cre","artifact")]
exclusions$gaps <- data.table::fread(gap_file,header=FALSE,select=1:3,
                                    col.names=c("chrom","start","end"),data.table=FALSE)
regions <- readRDS("44_valleys/tables/regions.rds")

# 1. The zero-based offset in a column such as total0 is a pool label,
# distinct from the genomic tile coordinate. Total includes untyped modC.
pools <- dna_pools()[c("sample_id","stage","batch","sex","condition")]
pools$offset <- seq_len(nrow(pools))-1L
print(pools)
write_precise(pools,file.path(tables,"libraries.tsv"))

# 2. Compare two possible weights in the first tile with five sites on
# chromosome 19. An average of site percentages need not equal the ratio
# of summed counts when CpGs are covered to different depths.
example <- common_dyads("chr19",pools)
runs <- rle(example$pos %/% 500L)
first_id <- runs$values[which(runs$lengths>=5L)[1]]
i <- which(example$pos %/% 500L == first_id)
values <- data.frame(pos=example$pos[i],modified=example$counts$total[i,1],depth=example$depth[i,1])
print(values)
print(with(values,c(equal_per_site=100*mean(modified/depth),equal_per_read=100*sum(modified)/sum(depth))))

# 3. Build all occupied windows, retain flags for narrower and wider masks,
# and add the four independent combinations of control reference halves.
measure_tiles <- function(chr) {
  dyads <- common_dyads(chr,pools)
  occupied <- rle(dyads$pos %/% 500L)
  starts <- occupied$values * 500L
  x <- tile_geometry(starts,occupied$lengths,chr,dyads,read_visibility(chr),genome[[chr]])
  x <- tile_overlaps(x,exclusions,peaks,length(genome[[chr]]))
  x <- tile_states(x,dyads$pos,regions[regions$chrom==chr, ])
  x <- cbind(x,tile_percent(dyads,x$n))
  primary <- x$clean & x$n>=5L
  saveRDS(x,file.path(tiles,paste0(chr,".rds")),compress=FALSE)
  cat(chr,nrow(x),"tiles,",sum(primary),"in primary set\n")
  data.frame(chrom=chr,basepairs=length(genome[[chr]]),tiles=nrow(x),dyads=sum(x$n),
             clean=sum(x$clean),clean_cg=sum(x$n[x$clean]),primary=sum(primary),
             n_primary=sum(x$n[primary]),visible_primary=sum(x$n[primary]-x$masked_cg[primary]))
}
parts <- parallel::mclapply(autosomes,measure_tiles,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(parts,is.data.frame,TRUE))
if (length(failed)) stop(autosomes[failed[1]]," ",parts[[failed[1]]])
support <- do.call(rbind,parts)
print(colSums(support[-1]))
write_precise(support,file.path(tables,"tiles.tsv"))
cat("Saved genome-wide DNA summaries in",tiles,"\n")
