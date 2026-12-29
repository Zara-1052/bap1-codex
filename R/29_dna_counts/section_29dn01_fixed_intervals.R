# 29_dna_counts/section_29dn01_fixed_intervals.R
# Which CpGs could affect the H3K36me2 comparison after a count release changes?
# Unit    one 4,001 bp summit interval or one side of an eligible summit
# Inputs  29j summit roster, 29s flank and sample rosters, 01a DNA pools and 01c release table
# Outputs ordered windows, pool registration and chromosome-level test assignments
# From research/R in mariner_env run
# Rscript 29_dna_counts/section_29dn01_fixed_intervals.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_dna_counts/tables"
source("29_sides/flank_panels.R")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
regions <- fread("29_joint/tables/joint_sites_all.tsv.gz",select=c("landmark","chrom","center"))
flanks <- fread("29_sides/tables/side_measures.tsv.gz",select=c("landmark","chrom","center"))
samples <- fread("29_sides/tables/side_dna_samples.tsv")
measurements <- fread("01_measurements/tables/evoc_samples.tsv")
control <- fread("01_measurements/tables/aligned.tsv")
seed <- 770110L
stopifnot(identical(samples$sample_id,measurements$sample_id),all(samples$stage==rep(c("P12","adult"),each=8)))
print(samples)
write_precise(samples,file.path(out,"pools.tsv"))

# 29dn01.1  Keep the two previous genomic populations fixed ----
# The center uses base coordinates, including 2,000 bases on
# either side of the single summit base. Flanks start from the
# 1 kb tile containing the summit. Genomic left and right do
# not depend on which side later receives the higher weight.
stopifnot(!anyDuplicated(regions$landmark),!anyDuplicated(flanks$landmark))
j <- match(flanks$landmark,regions$landmark)
stopifnot(!anyNA(j),identical(flanks$chrom,regions$chrom[j]),all(flanks$center==regions$center[j]))
core <- regions[,.(landmark,chrom,center,start=center-2000L,end=center+2001L,region="center",side="both")]
parts <- list(core)
for (band in bands) for (direction in directions) {
  offsets <- tile_offsets(band,direction)
  tile <- flanks$center%/%1000L
  d <- flanks[,.(landmark,chrom,center,start=(tile+offsets[1L])*1000L,
             end=(tile+offsets[2L])*1000L,region=band,side=direction)]
  parts[[paste(band,direction)]] <- d
}
windows <- rbindlist(parts)
windows[,index:=.I]
bad <- windows[start<0L | end>bp[chrom]]
if (nrow(bad)) {print(head(bad));stop("Genomic boundary outside mm10")}
stopifnot(nrow(windows)==31374L,!anyDuplicated(windows,by=c("landmark","region","side")))
print(windows[landmark==flanks$landmark[1]])
print(windows[,.(intervals=.N,width=unique(end-start)),by=.(region,side)])

# 29dn01.2  Preserve complete regions for independent direct checks ----
# The historical central and outer-right controls were the middle
# records in physical order within each chromosome. A second check
# selects 16 windows per chromosome without replacement.
windows[,c("tabix","direct"):=list(FALSE,FALSE)]
for (chr in autos) {
  i <- which(windows$chrom==chr)
  rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(seed+as.integer(sub("chr","",chr)))
  chosen <- sort(array_from_file(rng$choice(length(i),size=min(16L,length(i)),replace=FALSE))+1L)
  windows[i[chosen],direct:=TRUE]
  for (band in c("center","outer")) {
    rows <- windows[chrom==chr & region==band & side %in% c("both","right"),index]
    windows[rows[length(rows)%/%2L+1L],tabix:=TRUE]
  }
}
stopifnot(sum(windows$direct)==304L,sum(windows$tabix)==38L,
          sum(control$old_all)==18698755L,sum(control$absent_adult_new)==27L)
write_precise(windows,file.path(out,"windows.tsv.gz"))
write_precise(windows[direct==TRUE | tabix==TRUE],file.path(out,"control_windows.tsv"))
cat("Saved",nrow(windows),"windows and",nrow(samples),"pool identities in",out,"\n")
