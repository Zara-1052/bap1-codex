# 29_coding/section_29c10_count_regions.R
# Which site, gene and flanking intervals will receive each paired fragment?
# Unit    One physical BED interval with its site or gene key.
# Inputs  29a1–4 site cohorts, 29c05–08 gene masks and promoter checks.
# Outputs 29_coding/tables/ count_regions.rds, gene_fragment_intervals.tsv.gz and retention decisions.
# From research/R in mariner_env run
# Rscript 29_coding/section_29c10_count_regions.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
out <- "29_coding/tables"
root <- "29_polycomb/tables"
ub <- readRDS(file.path(root,"eligibility/summits.rds"))
prior <- fread(file.path(root,"legacy/original_me3_ac.tsv.gz"))
late <- fread(file.path(root,"legacy/late_reference.tsv.gz"))
assigned <- fread(file.path(out,"promoter_eligibility.tsv.gz"))[promoter_ok & interior_ok]
masks <- readRDS(file.path(out,"masks.rds"))
regions <- fread(file.path(out,"coding_segments.tsv.gz"))
long <- fread(file.path(out,"coding_long_segments.tsv.gz"))
blocks <- fread(file.path(out,"me1_blocks_parts.tsv.gz"))
positions <- fread(file.path(out,"me1_blocks_positions.tsv.gz"))

# 29c10.1  Full historical bodies and centred peaks are separate ----
# Number the historical acetylation panel before filtering. Index
# the late reference after selection. Preserve every eligible H2AK119ub
# summit, not only those that entered the final active-site comparison.
prior[,landmark:=paste0("legacy_",.I-1L)]
late[,landmark:=paste0("reference_",.I-1L)]
fields <- c("landmark","chrom","start","end","center")
sites <- rbind(ub[eligible==TRUE,..fields],late[,..fields],prior[clean==TRUE,..fields])
sites[,wide_clean:=clear_of_masks(centered_region(sites,10000L),masks)]
stopifnot(!anyDuplicated(sites$landmark),all(sites$center>0L))
print(sites[,.N,by=.(frame=sub("_.*","",landmark),wide_clean)])
write_precise(sites,file.path(out,"count_sites.tsv.gz"))

# 29c10.2  Count independent checks of the central 4,001 bases ----
# Those rows have their own site keys. The check on all 4,752
# positions guarantees the gene-counting path is aligned with the
# site-centred path before any gene-level comparison.
selected <- ub[candidate==TRUE]
checks <- cbind(centered_region(selected,2000L),id=selected$landmark,scope="check")
coding <- rbind(regions,long,checks)
stopifnot(!anyDuplicated(coding,by=c("scope","id","chrom","start","end")))

# 29c10.3  Reconstruct three disjoint measurements in each of the 701 genes ----
# A promoter can overlap another gene's local region. Within each
# selected gene all three parts must be disjoint. All interior tiles
# were already screened against every H2AK119ub summit in 29a4.
local <- cbind(ensembl=assigned$ensembl,centered_region(assigned,2000L),area="local")
promoter <- assigned[,.(ensembl,chrom,start=tss25-1000L,end=tss25+1000L,area="tss")]
interior <- rbindlist(lapply(autos,function(chr) {
  x <- readRDS(file.path(root,"interior",paste0(chr,".rds")))
  x[disjoint & ensembl %in% assigned$ensembl,.(ensembl,chrom,start,end,area="interior")]
}))
stopifnot(!anyDuplicated(assigned$ensembl),all(local$end<=promoter$start | local$start>=promoter$end),
          all(touching(interior,local)==0L))
j <- match(interior$ensembl,assigned$ensembl)
stopifnot(all(tabulate(j,nbins=nrow(assigned))==assigned$interior_tiles),
          all(interior$start>=promoter$end[j] | interior$end<=promoter$start[j]))
separate <- rbind(local,promoter,interior)
print(separate[,.N,by=area])
write_precise(separate,file.path(out,"gene_fragment_intervals.tsv.gz"))

# 29c10.4  Restrict a left-right comparison to complete flanks ----
# A summit lies in tile zero. All six side intervals must be
# available to compare positions without changing the site set.
# Keep the boundary audit including windows failing this restriction.
ranges <- data.table(region=c("inner","near","outer"),low=c(1L,3L,11L),high=c(2L,10L,50L))
lengths <- fread("04_reference/tables/sequence.tsv")
flanks <- list()
for (i in seq_len(nrow(ranges))) for (side in c("left","right")) {
  unit <- ranges[i]
  lo <- if (side=="left") -unit$high else unit$low
  hi <- if (side=="left") 1L-unit$low else 1L+unit$high
  piece <- selected[,.(landmark,chrom,center,held)]
  piece[,start:=(center%/%1000L+lo)*1000L]
  piece[,end:=(center%/%1000L+hi)*1000L]
  piece[,region:=unit$region]
  piece[,side:=side]
  good <- clear_of_masks(piece,masks)
  piece[,valid:=good & start>=0L & end<=lengths$length[match(chrom,lengths$chrom)]]
  flanks[[length(flanks)+1L]] <- piece
}
side_regions <- rbindlist(flanks)
excluded <- unique(side_regions[valid==FALSE,landmark])
side_regions[,selected:=!landmark %in% excluded]
write_precise(side_regions,file.path(out,"flank_support.tsv.gz"))
complete <- side_regions[selected==TRUE]
cat(uniqueN(complete$landmark),"complete sites out of",nrow(selected),"candidates\n")
stopifnot(uniqueN(complete$landmark)==4437L)

# 29c10.5  Keep block and part IDs even where a gene has one block ----
# Each block is the sum of its retained pieces. Also count each
# eligible gene as a separate check on the block denominator.
whole <- regions[scope=="coding" & id %in% positions$id,.(chrom,start,end,block= -1L,id,bp=end-start)]
by_block <- rbind(blocks,whole)
print(by_block[,.N,by=.(whole_gene=block<0L)])
saveRDS(list(sites=sites,genes=coding,blocks=by_block,separate=separate,flanks=complete),
        file.path(out,"count_regions.rds"))
cat("Saved interval lists and exclusions in",out,"\n")
