# 59_masking/section_59a_visible_sequence.R
# Which DNA positions were visible in the sequence used for chromatin alignment?
# Unit: a summit base, interval or observed CG dyad on an autosome.
# Inputs: 04a packed mm10 masks, 01b/c counts, 40a, 41 and 42 anchors, 46a summit labels.
# Outputs: 59_masking/tables/{centers.rds,source_counts.tsv,dna_mask.tsv}
# and visibility/chr*.rds
# Working directory: research/R
# Rscript 59_masking/section_59a_visible_sequence.R

suppressPackageStartupMessages(library(dplyr))
source("59_masking/mask_inputs.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
dir.create(mask_tables,recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(mask_root,"visibility"),showWarnings=FALSE)
marks <- c("atac","ac","ub","ring","me3")
frank <- as.data.frame(readRDS("41_development/tables/frank/anchors.rds"))
lineage <- as.data.frame(readRDS("42_lineage/tables/anchors.rds"))
peaks <- readRDS("46_ring_dna/tables/peaks.rds")
pools <- dna_pools()

# 1. Take each assay's own nominated positions before examining
# sequence availability. Frank and granule-lineage classes use
# different ages and independent selection rules.
lab <- bind_rows(lapply(marks,mask_summits))
external <- bind_rows(
   transmute(frank,chrom,center,source="frank",i=row_number()-1L,
             selected=clean & distal,direction=ac_class),
   transmute(lineage,chrom,center,source="lineage",i=row_number()-1L,
             selected=primary,direction=ref_type))
all_sites <- bind_rows(lab,external)
roster <- count(all_sites,source,selected)
print(roster)
write_precise(roster,file.path(mask_tables,"source_counts.tsv"))
chosen <- filter(all_sites,selected)
# Require all four fields so a repeated center in a different
# source cannot borrow the H2AK119ub or RING1B designation.
keys <- c("source","row","chrom","center")
annotations <- peaks %>% rename(source=panel) %>%
     select(all_of(keys),ub_direction,ring_direction,ac_direction,me3_direction,atac_direction)
unmatched <- anti_join(annotations,chosen,by=keys)
if (nrow(unmatched)) {print(head(unmatched));stop("A 46a peak is missing")}
centers <- left_join(chosen,annotations,by=keys,relationship="many-to-one")
stopifnot(nrow(centers)==nrow(chosen),sum(!is.na(centers$ub_direction))==nrow(annotations),
          all(centers$chrom %in% autosomes),!anyDuplicated(centers[c("source","i")]))
print(head(filter(centers,source=="ub",ub_direction=="gain",ring_direction=="gain")))

# 2. Distinguish an obscured summit from a partially obscured
# neighborhood. Compute this on a fixed reference independently
# of the number and quality of aligned chromatin fragments.
measure_mask <- function(chr) {
  rows <- which(centers$chrom==chr)
  grid <- common_dyads(chr,pools)
  mask <- read_visibility(chr)
  data <- window_visibility(mask,centers$center[rows],grid$pos)
  saveRDS(data$dyads,file.path(mask_root,"visibility",paste0(chr,".rds")))
  n <- colSums(data$dyads[visibility_sets])
  if (chr=="chr1") {
    print(head(data$dyads[data$dyads$unmasked & !data$dyads$flanks75, ]))
    print(head(data$windows))
  }
  cat(chr,n["all"],"observed dyads,",n["unmasked"],"visible in both bases\n")
  list(rows=rows,windows=data$windows,
       counts=data.frame(chrom=chr,grid=names(n),n=unname(n),ncenter=length(rows)))
}
parts <- parallel::mclapply(autosomes,measure_mask,mc.cores=workers,mc.preschedule=FALSE)
failed <- !vapply(parts,is.list,TRUE)
if (any(failed)) stop(autosomes[which(failed)[1]]," ",parts[which(failed)[1]])

# 3. Restore panel order before saving. A masked observed base
# remains measured DNA. The alternate supports change eligibility.
indices <- unlist(lapply(parts,"[[","rows"),use.names=FALSE)
stopifnot(identical(sort(indices),seq_len(nrow(centers))))
windows <- bind_rows(lapply(parts,"[[","windows"))
result <- bind_cols(centers,windows[order(indices), ])
counts <- bind_rows(lapply(parts,"[[","counts"))
print(counts %>% group_by(grid) %>% summarise(dyads=sum(n),summits=sum(ncenter)))
write_precise(counts,file.path(mask_tables,"dna_mask.tsv"))
saveRDS(result,file.path(mask_tables,"centers.rds"))
cat(nrow(result),"anchors with sequence support under",mask_root,"\n")
