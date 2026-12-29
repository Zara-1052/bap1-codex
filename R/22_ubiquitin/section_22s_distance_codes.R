# 22_ubiquitin/section_22s_distance_codes.R
# How much territory did the first distance analysis call simply “over 50 kb”?
# Historical analysis. For current distance estimates use 22k and 22l.
# Unit: a 50 bp autosomal bin, then a count cell in one H2AK119ub library.
# Inputs: control H3K27ac BED, 22a–b bin classes, 22d territories, 22j counts.
# Outputs: tables/historical/nine_bands/ territory and counts on the old codes.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22s_distance_codes.R

library(data.table)
setDTthreads(1L)
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/composition_sensitivity.R")
root <- "22_ubiquitin/tables"
out <- file.path(root,"historical/nine_bands")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
ac_file <- "/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi/K27ac_ctrl.bed"
acetylation <- read_bed(ac_file)
edges_bp <- c(500L,1000L,2000L,5000L,10000L,20000L,50000L)
distance_names <- c("in_peak","0-0.5kb","0.5-1kb","1-2kb","2-5kb","5-10kb",
                    "10-20kb","20-50kb",">50kb")
n_dist <- length(distance_names)
stopifnot(n_dist==length(edges_bp)+2L)

# 22s.1  Recover the first distance boundaries directly from the BED ----
# A control peak touching any part of the bin receives class zero.
# Otherwise distance is from the bin centre to the closest edge. The
# upper bound belongs to the shorter distance group at every exact tie.
class_from_peaks <- function(peaks,n_bins) {
  if (!nrow(peaks)) return(rep(n_dist-1L,n_bins))
  center <- (seq_len(n_bins)-1L)*50L+25L
  right <- sort(peaks$end)
  left <- sort(peaks$start)
  previous <- findInterval(center,right)
  following <- findInterval(center,left)+1L
  to_left <- center-c(-Inf,right)[previous+1L]
  to_right <- c(left,Inf)[following]-center
  distance <- pmin(to_left,to_right)
  code <- 1L + findInterval(distance,edges_bp,left.open=TRUE)
  code[overlap_bins(peaks,n_bins)] <- 0L
  code
}

# In the first encoding each RNA tier spans nine distance classes. Moving
# to twelve classes changed the integer codes, even for some proximal bins.
encode_old <- function(lab,ovl,dac,tierN,tierT) {
  lab + 8L*(ovl + 4L*(dac + n_dist*(tierN + 6L*tierT)))
}
n_cells <- 8L*4L*n_dist*6L*6L
lookup <- decode_counts(data.table(code=0:(8L*4L*12L*6L*6L-1L)))
lookup[,new_band:=distance_levels[dac+1L]]
lookup[,old_band:=distance_names[pmin(dac,n_dist-1L)+1L]]
lookup[,earlier:=encode_old(lab,ovl,pmin(dac,n_dist-1L),tierN,tierT)]
stopifnot(setequal(lookup$earlier,0:(n_cells-1L)))
print(lookup[lab==6L & ovl==0L & tierN==0L & tierT==0L,.(code,new_band,earlier,old_band)])
fwrite(lookup,file.path(out,"code_key.tsv.gz"),sep="\t")

# 22s.2  Test the conversion on every 50 bp bin ----
# If a later cell contained bins that the earlier program separated, we
# could not recover its original count by summing the later cells.
territories <- bands <- tiers <- list()
for (chr in mouse_autosomes) {
  annotation <- readRDS(file.path(root,"labels",paste0(chr,".rds")))
  expression <- readRDS(file.path(root,"labels",paste0(chr,"_extra.rds")))
  n <- length(annotation$lab)
  old_distance <- class_from_peaks(acetylation[chrom==chr],n)
  wrong <- which(old_distance!=pmin(expression$dac,n_dist-1L))
  if (length(wrong)) {
    i <- wrong[1]
    stop(chr," bin starting at ",(i-1L)*50L," moved from ",old_distance[i]," to ",expression$dac[i])
  }
  codes <- encode_old(annotation$lab,annotation$ovl,old_distance,expression$tierN,expression$tierT)
  territories[[chr]] <- data.table(chrom=chr,code=0:(n_cells-1L),
                                    bins=tabulate(codes+1L,nbins=n_cells))[bins>0L]
  bands[[chr]] <- data.table(chrom=chr,dac=0:(n_dist-1L),distance=distance_names,
                             bins=tabulate(old_distance+1L,nbins=n_dist))
  tiers[[chr]] <- data.table(chrom=chr,tier=0:5,
                             tierN=tabulate(expression$tierN+1L,nbins=6L),
                             tierT=tabulate(expression$tierT+1L,nbins=6L))
  cat(chr,n,"bins, over 50 kb",sum(old_distance==n_dist-1L),"\n")
}
territory <- rbindlist(territories)
fwrite(territory,file.path(out,"territory_by_chrom.tsv.gz"),sep="\t")
fwrite(rbindlist(bands),file.path(out,"distance_by_chrom.tsv"),sep="\t")
fwrite(rbindlist(tiers),file.path(out,"tier_by_chrom.tsv"),sep="\t")
direct <- territory[,.(bins=sum(bins)),by=code]
complete <- fread(file.path(root,"variant_territory.tsv"))[scheme=="main"]
complete[,earlier:=lookup$earlier[code+1L]]
converted <- complete[,.(bins=sum(bins)),by=.(code=earlier)]
check <- merge(direct,converted,by="code",all=TRUE)
stopifnot(all(check$bins.x==check$bins.y))
fwrite(direct,file.path(out,"territory.tsv"),sep="\t")

# 22s.3  Collapse counts inside each library and filter before taking logs ----
# The two alternate references, duplicate policies and length filters must
# never be pooled. Only the main code includes the H3K27ac distance band.
later <- fread(file.path(root,"sensitivity/variant_counts.tsv.gz"))
earlier <- copy(later)
earlier[scheme=="main",code:=lookup$earlier[code+1L]]
counts <- earlier[,.(count=sum(count)),by=.(mapping,srr,variant,scheme,code)]
depths <- function(x) x[,.(total=sum(count)),by=.(mapping,srr,variant,scheme)]
balance <- merge(depths(counts),depths(later),by=c("mapping","srr","variant","scheme"),
                 all=TRUE,suffixes=c("_nine","_twelve"))
stopifnot(all(balance$total_nine==balance$total_twelve))
fwrite(counts,file.path(out,"variant_counts.tsv.gz"),sep="\t")
fwrite(balance,file.path(out,"library_totals.tsv"),sep="\t")

# Follow one distal domain from the earlier label to the later subdivisions.
example <- later[scheme=="main" & mapping=="lab" & srr=="SRR37101563" & variant=="q30_dedup"]
trace <- merge(example,lookup,by="code")[lab==6L & old_band==">50kb"]
print(trace[,.(measured_fragments=sum(count)),by=new_band])
cat(nrow(later),"cells became",nrow(counts),"nonempty cells. Saved to",out,"\n")
