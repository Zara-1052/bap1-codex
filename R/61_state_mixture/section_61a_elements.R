# 61_state_mixture/section_61a_elements.R
# Which normal cell populations can we compare to bulk ATAC at the same sites?
# Unit: a 501 bp atlas element, a reference library × cell type, or a bulk preparation.
# Inputs: 04a historical mask, 42a–b atlas, 45l,u nominations, 46c fragment metadata.
# Outputs: 61_state_mixture/tables/elements.rds, states.tsv, p63_omitted.tsv, bulk.tsv.
# Working directory: research/R
# Rscript 61_state_mixture/section_61a_elements.R

source("shared/precision.R")
source("61_state_mixture/states.R")
out <- "61_state_mixture/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
atlas <- "42_lineage/tables"
tiles <- readRDS("45_acquisition/tables/windows.rds")
summits <- readRDS("45_acquisition/tables/ring_early_only.rds")
sequence_info <- read.delim("04_reference/tables/sequence.tsv")
fasta <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10_full/mm10.fa")
data.table::setDTthreads(1)

# 1. The same preparation supplies all ATAC measurements at every site.
# ATACctrl1 and ATACmut1 are distinct animals. Their shared number is not a pairing key.
metadata <- read.delim("46_ring_dna/tables/fragment_counts.tsv")
adult <- subset(metadata,mark=="atac")
stopifnot(!anyDuplicated(adult$name),!anyDuplicated(adult$sample),
          setequal(adult$name,bulk_names),all(adult$sex=="male" & adult$stage=="adult" &
          adult$assembly=="lab" & adult$included))
bulk <- adult[match(bulk_names,adult$name), c("name","sample","stage","gt","age","sex",
  "collection","assembly","proper","q30","unique","short","nucleosomal","long","file","source")]
stopifnot(all(bulk$gt==ifelse(mutant,"mut","ctrl")),
          all(bulk$collection==ifelse(batch=="March","2025-03-10","2025-07-31")))
print(bulk[c("name","sample","age","collection","unique")])
write_precise(bulk,file.path(out,"bulk.tsv"))

# 2. Distinguish the full atlas index (order, zero-based) from the autosomal
# position (row number minus one). Adjacent intervals can touch but never overlap.
cre <- readRDS(file.path(atlas,"anchors.rds"))
elements <- cre[c("peak","chrom","start","end","annotation","ref_type","order","center","clean",
                  "tss_distance","cgi","primary","external_ctcf")]
labels <- data.table::fread(file.path(atlas_files,"Mouse_Cereb_ATAC_CRE_info.txt"),select="peak")$peak
stopifnot(all(elements$peak==labels[elements$order+1L]),!anyDuplicated(elements$order),
          all(elements$end==elements$start+501L),all(elements$center==elements$start+250L),
          setequal(unique(elements$chrom),autosomes))
stopifnot(!anyDuplicated(tiles[c("chrom","start")]),all(tiles$center==tiles$start+250L),
          all(tiles$end==tiles$start+500L),!anyDuplicated(summits[c("chrom","center","early","late")]),
          setequal(summits$group,c("R_gain","R_below")),!any(tiles$flag_both & tiles$flag_neither))

# Look on either side of each query, preferring the lower coordinate at equal distance.
nearest_center <- function(query,reference) {
  index <- integer(nrow(query))
  for (chr in unique(query$chrom)) {
    i <- which(query$chrom==chr)
    j <- which(reference$chrom==chr)
    j <- j[order(reference$center[j])]
    z <- query$center[i]
    p <- reference$center[j]
    left <- findInterval(z,p)
    a <- pmax(1L,left)
    b <- pmin(length(p),left+1L)
    index[i] <- j[ifelse(abs(z-p[a])<=abs(z-p[b]),a,b)]
  }
  stopifnot(all(query$chrom==reference$chrom[index]))
  data.frame(index=index,distance=abs(query$center-reference$center[index]))
}
clean <- subset(elements,clean)
for (sites in list(tiles,summits)) {
  nearest <- nearest_center(sites,clean)
  stopifnot(all(sites$cre_order==clean$order[nearest$index]),
            all(sites$cre_distance==nearest$distance))
}
# Exclude the entire nominated population, including sites selected by another split.
all_targets <- unique(rbind(tiles[c("chrom","center")],summits[c("chrom","center")]))
elements$nearest_target <- nearest_center(elements,all_targets)$distance
elements$away <- elements$nearest_target>5000L
elements$nearby_peak <- ave(elements$center,elements$chrom,FUN=function(p)
  pmin(c(Inf,diff(p)),c(diff(p),Inf)))
stopifnot(all(elements$nearby_peak>=501L))

# 3. A clean peak could still contain Ns in the historical genome.
# Read the mask at zero-based coordinates. The first bit in a byte is the leftmost base.
count_visible <- function(packed,position) {
  bytes <- as.integer(packed[position%/%8L+1L])
  as.integer(bitwAnd(bytes,bitwShiftL(1L,7L-position%%8L))!=0L)
}
visibility <- function(chr,center) {
  reference <- sequence_info[sequence_info$chrom==chr,]
  mask <- readRDS(file.path("04_reference/masks",paste0(chr,".rds")))
  stopifnot(min(center)>325L,max(center)+326L<mask$length,mask$length==reference$length)
  n_ones <- vapply(0:255,function(j)sum(as.integer(intToBits(j))),integer(1))
  stopifnot(sum(tabulate(as.integer(mask$packed)+1L,256L)*n_ones)==mask$length-reference$N_historical)
  seq <- charToRaw(as.character(Rsamtools::scanFa(fa,param=GenomicRanges::GRanges(
    chr,IRanges::IRanges(1L,mask$length)))[[1]]))
  stopifnot(paste0(openssl::sha256(seq))==reference$sha_full)
  p <- outer(as.integer(center),-325L:325L,"+")
  ok <- matrix(count_visible(mask$packed,as.vector(p)),nrow=length(center))
  core <- 76L:576L
  # FASTA indices in R are one-based. Do not count a CpG spanning the right edge.
  nt <- matrix(seq[p[,core]+1L],nrow=length(center))
  is_c <- nt==charToRaw("C")
  is_g <- nt==charToRaw("G")
  data.frame(visible=rowSums(ok[,core]),visible75=rowSums(ok),
    visible_center=rowSums(ok[,226L:426L]),gc=rowSums(is_c|is_g),
    cg=rowSums(is_c[,1:500] & is_g[,2:501]),other=rowSums(nt==charToRaw("N")))
}
fa <- Rsamtools::FaFile(fasta)
open(fa)
for (chr in autosomes) {
  i <- which(elements$chrom==chr)
  info <- visibility(chr,elements$center[i])
  elements[i,names(info)] <- info
  cat(chr,length(i),"elements,",sum(info$visible==501),"fully readable\n")
}
close(fa)
elements$clear <- elements$clean & elements$visible==501L
stopifnot(!any(elements$clear & elements$other>0))
print(with(elements,table(clean,clear,away)))
saveRDS(elements,file.path(out,"elements.rds"))

# 4. Require both atlas series and at least ten nuclei pooled for each class.
# Separate the all-clean, fully readable and distant denominators before fitting any model.
samples <- as.data.frame(readRDS(file.path(atlas,"samples.rds")))
counts <- readRDS(file.path(atlas,"counts.rds"))
stopifnot(identical(colnames(counts),samples$key_id),identical(rownames(counts),labels),
          all(colSums(counts)==samples$access_counts),!anyDuplicated(samples$key_id))
samples$row <- seq_len(nrow(samples))-1L
state_libraries <- function(name) {
  d <- samples[samples$Dev_stage==age_names[name] & samples$Cell_type==type_names[name],]
  d <- d[order(d$Sex),]
  stopifnot(identical(d$Sex,c("F","M")),sum(d$n)>=10L)
  signal <- counts[elements$order+1L,d$key_id]
  d$state <- name
  d$clean_signal <- colSums(signal[elements$clean,])
  d$clear_signal <- colSums(signal[elements$clear,])
  d$anchor_signal <- colSums(signal[elements$clear & elements$away,])
  d
}
print(state_libraries("P14diff"))
states <- do.call(rbind,lapply(state_names,state_libraries))
omitted <- subset(samples,Dev_stage=="P63" & !key_id %in% states$key_id)
stopifnot(max(tapply(omitted$n,omitted$Cell_type,sum))<10L)
print(omitted[c("key_id","n")])
write_precise(states,file.path(out,"states.tsv"))
write_precise(omitted,file.path(out,"p63_omitted.tsv"))
cat(sum(states$n),"nuclei retained and",sum(omitted$n),"P63 nuclei omitted. Tables in",out,"\n")
