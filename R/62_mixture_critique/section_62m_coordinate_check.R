# 62_mixture_critique/section_62m_coordinate_check.R
# Does a separate coordinate join reproduce the profiles without using the first cell aggregation?
# Unit    One common mm10 CpG, then an explicitly joined chromosome × start key.
# Inputs  62a dyads, 62d ranks, 62k counts, 62l levels, 45a sample sheet and paired atlas halves.
# Outputs 62_mixture_critique/tables/verified.tsv and independent_levels.tsv.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62m_coordinate_check.R

source("62_mixture_critique/dna_inputs.R")
source("62_mixture_critique/chromosome_resampling.R")
levels <- subset(read.delim(file.path(out,"laas_levels.tsv")),coverage=="five" & mature==7 & !additional)
ranks <- read.delim(file.path(out,"ranks.tsv.gz"))
libraries <- read.delim("45_acquisition/tables/libraries.tsv")
windows <- readRDS(file.path(out,"windows.rds"))
dyads <- readRDS(file.path(out,"dyads.rds"))
n <- length(dyads$index)

# 1. Combine the two independently stored half matrices and both strands
# within each cell type. No per-nucleus summaries from 62b enter here.
reference <- vapply(seven,function(cell) {
  both <- lapply(0:1,function(half) {
    d <- read_direction(file.path("atlas",paste(cell,half,sep="_")),"counts")$counts
    stopifnot(nrow(d)==n)
    d[,1,]+d[,2,]
  })
  totals <- both[[1]]+both[[2]]
  measured_percent(totals[,1],totals[,2])
},numeric(n))

# 2. Recover the grid by exact position. Use the stored single-precision
# laboratory percentages to test the rounding sensitivity of 62l.
chrom <- windows$chrom[dyads$index]
earlier <- matrix(NA_real_,n,2L,dimnames=list(NULL,c("P7","P21")))
for (number in 1:19) {
  data <- readRDS(file.path(out,"mapped",paste0(autosomes[number],".rds")))
  i <- which(chrom==number)
  loc <- match(dyads$pos[i],data$pos10)
  stopifnot(!anyNA(loc),all(loc==dyads$grid[i]+1L))
  counts <- data$counts[loc,,]
  valid <- rowSums(counts[,,2]>=5L)==2L
  stopifnot(all(data$strand[loc[valid]]!=0))
  earlier[i[valid],] <- 100*counts[valid,,1]/counts[valid,,2]
}
values <- cbind(dyads$stored,earlier,reference)
valid <- complete.cases(values)
start <- dyads$pos%/%500L*500L
key <- paste(chrom[valid],start[valid],sep="/")
sums <- rowsum(values[valid,],key,reorder=FALSE)
size <- tabulate(match(key,rownames(sums)))
means <- sums/size

# 3. Select by complete chromosome and tile start, then inspect all
# 17 independent values per assignment, arm and percentile threshold.
reports <- details <- list()
for (j in seq_len(nrow(levels))) {
  row <- levels[j,]
  screen <- as.character(row$screen)
  selection <- ranks[ranks$screen==screen & ranks$arm==row$arm &
                     ranks$rank<=ceiling(row$pct*ranks$total/100),]
  match_key <- paste(selection$chrom,selection$start,sep="/")
  stopifnot(!anyDuplicated(match_key))
  included <- which(rownames(means) %in% match_key)
  stopifnot(length(included)==row$windows,sum(size[included])==row$dyads)
  profile <- colMeans(means[included,c("P7","P21",seven)])
  for (age in c("P12","adult")) {
    k <- if (age=="P12") 1L else 2L
    batch <- 3L-as.integer(substr(screen,k,k))
    assay <- libraries[libraries$stage==age,]
    assay <- if (age=="adult") assay[assay$batch==batch,] else assay[endsWith(assay$sample_id,as.character(batch)),]
    for (r in seq_len(nrow(assay))) {
      label <- paste(age,if (assay$condition[r]=="control") "C" else "M",
                     toupper(substr(assay$sex[r],1,1)),sep="_")
      profile[label] <- mean(means[included,assay$sample_id[r]])
    }
  }
  stopifnot(length(profile)==17L)
  first <- as.numeric(row[names(profile)])
  # The comparison program read the original 12-digit text export.
  rounded <- as.numeric(sprintf("%.12g",first))
  delta <- as.numeric(profile)-rounded
  stopifnot(max(abs(delta))<1e-5)
  detail <- data.frame(row[c("screen","arm","pct")],profile=names(profile),computed=profile,
    primary=first,source_precision=rounded,difference=delta,row.names=NULL)
  details[[j]] <- detail
  reports[[j]] <- data.frame(row[c("screen","arm","pct")],windows=length(included),dyads=sum(size[included]),
                             profiles=length(profile),worst_error=max(abs(delta)))
}
result <- do.call(rbind,reports)
print(result)
write_precise(result,file.path(out,"verified.tsv"))
write_precise(do.call(rbind,details),file.path(out,"independent_levels.tsv"))
cat(sum(result$profiles),"profile checks saved to",out,"\n")
