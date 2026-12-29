# 81_joint_sites/section_81b_common_CG.R
# How do matching CpG support and coverage alter DNA profiles around the same centers?
# Unit: a region and band for each of sixteen evoC pools.
# Inputs: 01b–c site counts, 04a masks, unmasked mm10, 45a/45l tiles
# and 80b centers. M and H are classified calls. T includes untyped calls.
# Outputs: 81_joint_sites/cg/chr*.rds and tables/{CG_support,CG_example}.tsv
# Working directory: research/R
# Rscript 81_joint_sites/section_81b_common_CG.R

source("81_joint_sites/site_geometry.R")
source("38_gene_contacts/sites.R")
source("shared/dyad_counts.R")
source("45_acquisition/trajectories.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
fasta <- file.path(Sys.getenv("BAP1_FASTA_DIR","04_reference/fasta"),"major.fa")
if (!file.exists(fasta)) fasta <- file.path(work,"reference_data/mm10.fa")
folder <- file.path(joint_root,"cg")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
regions <- region_key()
sizes <- mm10_lengths()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
pools <- read.delim("45_acquisition/tables/libraries.tsv")
minimum_depth <- 5L
data.table::setDTthreads(1L)

# 1. Use the major reference for GC abundance and the historical
# alignment mask for the separate readability variables. Count each
# piece between consecutive interval boundaries just once.
sequence_counts <- function(chr,arms,dyads,index) {
  ref <- Rsamtools::scanFa(fasta,param=GenomicRanges::GRanges(chr,IRanges::IRanges(1L,sizes[chr])))[[1]]
  letters <- as.raw(ref)
  stopifnot(all(letters[dyads$ref+1L]==as.raw(2L)),all(letters[dyads$ref+2L]==as.raw(4L)))
  cuts <- sort(unique(as.integer(arms)),method="radix")
  views <- Biostrings::Views(ref,start=head(cuts,-1)+1L,end=tail(cuts,-1))
  bases <- Biostrings::letterFrequency(views,c("C","G","N"))
  pointer <- matrix(match(arms,cuts)-1L,ncol=4L)
  totals <- lapply(c("C","G","N"),function(key) arm_sum(c(0,cumsum(bases[,key])),pointer))
  mask <- read_visibility(chr)
  visible <- visibility_counts(mask,c(arms[,1],arms[,3]),c(arms[,2],arms[,4]))
  readable <- rowSums(matrix(visible,ncol=2L))
  covered <- visible_dyads(mask,dyads$pos)
  data.frame(nref=dyad_index(dyads$ref,arms)$n,readable,
       readCG=as.integer(measure_arms(covered,index$edges)),
       nC=totals[[1]],nG=totals[[2]],nN=totals[[3]])
}

# 2. Locate the same CpGs in all pools, with a stricter version
# requiring at least five classified-or-untyped calls in each.
# Average percentages across sites. Preserve summed counts as a
# separate input for later coverage-weighted alternatives.
per_chromosome <- function(chr) {
  x <- common_calls(chr)
  stopifnot(identical(dimnames(x$counts)[[2]],pools$sample_id))
  panel <- regions[regions$chrom==chr, ]
  query <- joint_boundaries(panel)
  arms <- query$arms
  index <- dyad_index(x$pos,arms)
  geometry <- sequence_counts(chr,arms,x,index)
  width <- (arms[,2]-arms[,1])+(arms[,4]-arms[,3])
  good <- rowSums(x$depth<minimum_depth)==0L
  n5 <- as.integer(measure_arms(good,index$edges))
  n <- index$n
  stopifnot(all(n<=geometry$nref),all(n5<=n),all(geometry$readCG<=n))
  values <- data.frame(row=query$row,width,geometry,nCG=n,nCG5=n5)
  for (j in 1:16) {
    for (label in c("M","H","T")) {
      percent <- 100*x$counts[,j,label]/x$depth[,j]
      values[[paste0(label,j-1L)]] <- measure_arms(percent,index$edges,n)
      if (label=="T") values[[paste0("T5_",j-1L)]] <- measure_arms(percent*good,index$edges,n5)
    }
    values[[paste0("cov",j-1L)]] <- measure_arms(x$depth[,j],index$edges)
    values[[paste0("mod",j-1L)]] <- measure_arms(x$counts[,j,"T"],index$edges)
  }
  values$zone <- query$zone
  # 3. The first six bands exactly partition ±12.5 kb. The
  # center of a developmental tile recreates its entire 500 bp span.
  for (name in c("nref","readable","readCG","nC","nG","nN","width","nCG","nCG5")) {
    all <- matrix(values[[name]],nrow=nrow(panel))
    stopifnot(all(rowSums(all[,1:6])==all[,8]))
  }
  windows <- which(panel$panel=="window")
  previous <- read_500(chr)
  i <- match(panel$start[windows],previous$start)
  stopifnot(!anyNA(i),all(values$nCG[windows]==panel$n[windows]))
  error <- abs(as.matrix(previous[i,paste0("total",0:15)])-as.matrix(values[windows,paste0("T",0:15)]))
  stopifnot(all(error<=1e-5+1e-6*abs(as.matrix(values[windows,paste0("T",0:15)]))))
  if (chr=="chr1") {
    first <- which(x$pos>=arms[1,1] & x$pos<arms[1,4])
    print(values[1,c("row","zone","nCG","nCG5","T8","M8","H8","cov8","mod8")])
    if (length(first)) {
      trace <- data.frame(chrom=chr,row=panel$row[1],pos=x$pos[first],good=good[first],
                   x$counts[first,9, ,drop=TRUE],depth=x$depth[first,9])
      print(head(trace))
      write_precise(trace,file.path(joint_tables,"CG_example.tsv"))
    }
  }
  saveRDS(values,file.path(folder,paste0(chr,".rds")))
  cat(chr,nrow(panel),"locations,",length(windows),"developmental windows\n")
  data.frame(chrom=chr,locations=nrow(panel),windows=length(windows),common=length(x$pos),
             five=sum(good),max_gap=max(error))
}
parts <- parallel::mclapply(autosomes,per_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])
report <- do.call(rbind,parts)
write_precise(report,file.path(joint_tables,"CG_support.tsv"))
cat("Saved all",sum(report$locations),"sets of CG profiles in",folder,"\n")
