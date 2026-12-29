# 88_maturation/section_88m14_direct_dyads.R
# Is the core comparison still unusual when 7- and 79-week animals enter the reference?
# Unit: one directly sliced set of shared mm10 CpGs around a raw-U matched window.
# Inputs: 01b–c integer grids, 45s ages, 56d WGBS, 59 rematch, 60e counts and 62k Laas mapping.
# Outputs: tables/direct_windows.rds, direct_weights.rds, direct_accessions.tsv and direct_support.tsv.
# Working directory: research/R
# Rscript 88_maturation/section_88m14_direct_dyads.R

suppressPackageStartupMessages(library(dplyr))
source("88_maturation/maturation_sites.R")
source("60_composition/library_grid.R")
p <- load_mature("panel")
prior <- as.data.frame(readRDS("59_masking/tables/rematch_ub_6_windows.rds"))
public <- read.delim("45_acquisition/tables/TAB_sources.tsv")
hashes <- read.delim("56_direction/tables/files_WGBS.tsv")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
data.table::setDTthreads(1L)

# 1. Start again at the raw match, linking by chromosome and
# left boundary. Check the surviving locations, arms and assignments
# without using a previously normalized weight.
raw <- prior %>% filter(scenario=="read_only") %>%
       mutate(assignment=paste0("w",early,adult,test_sex))
unmatched <- anti_join(raw,p,by=c("chrom","start"))
joined <- inner_join(raw,select(p,row,chrom,start),by=c("chrom","start"),relationship="many-to-one")
weights <- select(joined,row,assignment,arm,weight)
direct <- filter(p,row %in% weights$row)
stopifnot(!anyDuplicated(weights[c("row","assignment")]),all(direct$panel=="window"))
print(count(unmatched,arm))
saveRDS(weights,file.path(mature_tables,"direct_weights.rds"))
saveRDS(unmatched,file.path(mature_tables,"direct_exclusions.rds"))

# 2. Only WGBS contributes here. Keep all four He mice separate.
# These are strand counts mapped from mm9 in 56d. The labels a and b
# are biological replicates, independent of the TAB technical lanes.
he <- public %>% filter(assay=="WGBS") %>%
     transmute(gsm,week,rep,profile=paste0("weeks",week,letters[rep]),
               file=file.path("56_direction",paste0(gsm,".rds"))) %>%
     left_join(hashes,by=c("gsm"="sample"),relationship="one-to-one")
stopifnot(all(he$week==c(7,7,79,79)),all(he$rep==c(1,2,1,2)))
print(he[c("gsm","week","rep","profile")])
he_counts <- setNames(lapply(seq_len(nrow(he)),function(i) {
  file <- he$file[i]
  stopifnot(digest::digest(file=file,algo="sha256",serialize=FALSE)==he$sha256[i])
  readRDS(file)
}),he$profile)
write_precise(he,file.path(mature_tables,"direct_accessions.tsv"))
keys <- load_grid()
cell_counts <- setNames(lapply(mature_cells[1:7],get_counts),mature_cells[1:7])

# 3. Enumerate the two arms of each band on the updated Laas
# position grid. This route uses direct means, not prefix sums.
# A half-base offset tests exactly the half-open boundary rule.
slice_bands <- function(pos,regions) {
  blocks <- lapply(names(bands),function(zone) {
    lo <- bands[[zone]][1]
    hi <- bands[[zone]][2]
    center <- regions$center
    to <- function(x) findInterval(center+x,pos,left.open=TRUE)
    a <- to(-hi)
    b <- to(-lo)
    c <- to(lo)
    d <- to(hi)
    indices <- lapply(seq_along(center),function(i) {
      rows <- c(a[i]+seq_len(b[i]-a[i]),c[i]+seq_len(d[i]-c[i]))
      distance <- abs(pos[rows]-center[i]+.5)
      stopifnot(length(rows)>0,all(distance>lo & distance<hi))
      rows
    })
    data.frame(row=regions$row,band=zone,ids=I(indices))
  })
  do.call(rbind,blocks)
}
one_chromosome <- function(i) {
  chromosome <- mature_chrom[i]
  regions <- direct[direct$chrom==chromosome,]
  laas <- readRDS(file.path("62_mixture_critique/tables/mapped",paste0(chromosome,".rds")))
  pos <- laas$pos10
  spans <- slice_bands(pos,regions)
  selected <- sort(unique(unlist(spans$ids)),method="radix")
  map <- integer(length(pos))
  map[selected] <- seq_along(selected)
  loci <- pos[selected]
  source <- read_sites(chromosome)$pos
  lab_rows <- match(loci,source)
  stopifnot(!anyNA(lab_rows))
  lab <- do.call(cbind,lapply(c("P12","adult"),function(stage) {
    counts <- read_counts(stage,chromosome)[lab_rows,,]
    modified <- counts[,,"num_modC"]
    at_sites(modified,modified+counts[,,"num_C"])
  }))
  stopifnot(all(is.finite(lab)))
  colnames(lab) <- dna_columns
  k <- i*2^28+loci
  z <- findInterval(k,keys)
  stopifnot(all(keys[z]==k))
  cells <- vapply(cell_counts,function(x) at_sites(x[z,1],x[z,2]),numeric(length(z)))
  depth <- laas$counts[selected,,"depth"]
  young <- at_sites(laas$counts[selected,,"modified"],depth)
  young[rowSums(depth<5)>0,] <- NA_real_
  older <- vapply(he_counts,function(file) {
    h <- file[[chromosome]]
    stopifnot(dim(h)[1]==length(pos))
    n <- rowSums(h[selected,,"n"])
    rate <- at_sites(rowSums(h[selected,,"m"]),n)
    rate[n<3] <- NA_real_
    rate
  },numeric(length(selected)))

  # 4. Each comparison uses one common site set for all its
  # measurements, even when a particular age would support more.
  sets <- list(c1_depth5=cbind(lab,young,cells[,"Granule",drop=FALSE]),
               c7_depth5=cbind(lab,young,cells),
               he=cbind(lab,young,cells[,"Granule",drop=FALSE],older))
  tables <- lapply(names(sets),function(tag) {
    x <- sets[[tag]]
    ok <- complete.cases(x)
    use <- lapply(spans$ids,function(j) {ix <- map[j];ix[ok[ix]]})
    counts <- lengths(use)
    covered <- which(counts>0)
    mean <- t(vapply(use[covered],function(ix) colMeans(x[ix,,drop=FALSE]),numeric(ncol(x))))
    colnames(mean) <- colnames(x)
    data.frame(row=spans$row[covered],chrom=i,band=spans$band[covered],source=tag,
                 n=counts[covered],mean,row.names=NULL)
  })
  cat(chromosome,nrow(regions),"centers,",nrow(spans),"direct slices\n")
  bind_rows(tables)
}
direct_results <- parallel::mclapply(seq_along(mature_chrom),one_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(direct_results,is.data.frame,TRUE))
if (length(bad)) stop(mature_chrom[bad[1]]," ",direct_results[[bad[1]]])
profiles <- bind_rows(direct_results)
support <- profiles %>% group_by(source,band) %>% summarize(windows=n(),dyads=sum(n),.groups="drop")
print(support)
saveRDS(profiles,file.path(mature_tables,"direct_windows.rds"))
write_precise(support,file.path(mature_tables,"direct_support.tsv"))
cat(nrow(profiles),"direct averages in",mature_tables,"\n")
