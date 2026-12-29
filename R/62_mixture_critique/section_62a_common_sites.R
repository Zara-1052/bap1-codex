# 62_mixture_critique/section_62a_common_sites.R
# Which common CpG dyads support the two disjoint normal-gain groups?
# Unit    A 500 bp candidate tile, a CpG dyad, or a laboratory DNA pool.
# Inputs  45l windows, 45a pool labels and selected laboratory and pilot arrays from direction.
# Outputs 62_mixture_critique/tables/windows.rds, libraries.tsv, dyads.rds and lab_means.rds.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62a_common_sites.R

source("62_mixture_critique/dna_inputs.R")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
windows <- readRDS("45_acquisition/tables/windows.rds")
libraries <- read.delim("45_acquisition/tables/libraries.tsv")

# 1. The two marks in A must both increase. B requires acetylation loss.
# Remove overlapping labels before applying the age screen. A positive
# change in B minus A compares mutant-control differences in that order.
a <- windows$k4_pool>=10 & windows$k4_d>.5 & windows$ring_pool>=10 & windows$ring_d>.5
b <- windows$ac_pool>=10 & windows$ac_d<(-.5)
stopifnot(all(a==windows$flag_both),all(b==windows$flag_ac_loss),!anyDuplicated(windows[c("chrom","start")]))
print(table(both=a,acetylation_loss=b))
windows$arm <- ifelse(a & !b,"A",ifelse(b & !a,"B","other"))
windows$chrom <- as.integer(sub("chr","",windows$chrom))
windows <- windows[order(windows$chrom,windows$start),]
windows$site <- seq_len(nrow(windows))-1L
rownames(windows) <- NULL
print(with(windows,table(arm,gain11)))
print(head(subset(windows,arm=="A" & gain11,select=c(site,chrom,start,n,k4_d,ring_d,ac_d))))
saveRDS(windows,file.path(out,"windows.rds"))

# 2. Use the metadata positions as zero-based offsets in each 16-column
# laboratory matrix. The screen holds out the other P12 suffix and adult batch.
suffix <- sub(".*-","",libraries$sample_id)
suffix[suffix %in% c("F","M")] <- "1"
libraries$rep <- libraries$batch
early <- libraries$stage=="P12"
libraries$rep[early] <- as.integer(suffix[early])
stopifnot(identical(libraries$offset,0:15),!anyDuplicated(libraries[c("stage","sex","rep","condition")]))
print(libraries)
write_precise(libraries,file.path(out,"libraries.tsv"))
paths <- vapply(c(file.path("selected",autosomes),donors),direction_file,"")
manifest <- data.frame(input=names(paths),source=paths,bytes=file.size(paths),sha256=vapply(paths,sha,""))
write_precise(manifest,file.path(out,"dyad_inputs.tsv"))

# 3. Percentages were stored in single precision. Recover the integer
# numerator before dividing again. The fifth column is total called depth.
# A pilot sample has two strands and two count fields at each grid index.
selected <- list()
for (chr in autosomes) {
  number <- as.integer(sub("chr","",chr))
  i <- which(windows$chrom==number)
  d <- read_direction(file.path("selected",chr),c("pos","grid","lab"))
  index <- rep(i,windows$n[i])
  stopifnot(all(diff(d$pos)>=2L),all(d$pos%/%500L*500L==windows$start[index]),
            identical(dim(d$lab),c(length(index),16L,5L)),all(diff(d$grid)>0L))
  depth <- d$lab[,,5]
  stopifnot(all(depth>=1 & depth==floor(depth)))
  modified <- round(d$lab[,,1]*depth/100)
  percent <- measured_percent(modified,depth)
  error <- max(abs(percent-d$lab[,,1]))
  if (error>5e-6) stop(chr," largest discrepancy in modified CG ",error)
  storage.mode(depth) <- storage.mode(modified) <- "integer"
  pilot <- vapply(donors,function(sample) {
    counts <- read_direction(sample,chr)[[chr]][d$grid+1L,,,drop=FALSE]
    modified <- counts[,1,1]+counts[,2,1]
    total <- counts[,1,2]+counts[,2,2]
    measured_percent(modified,total)
  },numeric(length(index)))
  selected[[chr]] <- list(index=index,pos=d$pos,grid=d$grid,modified=modified,
                          depth=depth,pilot=pilot,stored=d$lab[,,1])
  cat(chr,length(index),"dyads. Maximum restoration error",error,"percentage points\n")
}
dyads <- list(index=unlist(lapply(selected,"[[","index"),use.names=FALSE),
              pos=unlist(lapply(selected,"[[","pos"),use.names=FALSE),
              grid=unlist(lapply(selected,"[[","grid"),use.names=FALSE))
for (field in c("modified","depth","pilot","stored")) {
  dyads[[field]] <- do.call(rbind,unname(lapply(selected,"[[",field)))
  if (field!="pilot") colnames(dyads[[field]]) <- libraries$sample_id
}
stopifnot(all(tabulate(dyads$index)==windows$n))
saveRDS(dyads,file.path(out,"dyads.rds"))

# 4. Use the archived screen for membership. Keep any disagreements
# with recomputed double precision near the 20 percentage-point boundary.
percent <- measured_percent(dyads$modified,dyads$depth)
lab <- window_means(dyads$index,percent)$means
for (code in screens) {
  young <- screen_pools(libraries,code,"P12","control",held=FALSE)
  adult <- screen_pools(libraries,code,"adult","control",held=FALSE)
  delta <- rowMeans(lab[,adult])-rowMeans(lab[,young])
  changed <- (delta>=20)!=windows[[paste0("gain",code)]]
  stopifnot(all(abs(delta[changed]-20)<1e-5))
  cat(code,sum(changed),"near-boundary decisions differ,",sum(changed & windows$arm!="other"),
      "in the two analysis arms\n")
}
saveRDS(lab,file.path(out,"lab_means.rds"))
cat(length(dyads$index),"CpGs assigned to",nrow(windows),"windows. Saved to",out,"\n")
