# 21_variant/grid_windows.R
# Assemble preassigned adjacent pairs without selecting a chromatin center.
# All windows start and end on the initial tiled grid.
grid_widths <- c(1L,2L,4L,8L,16L,25L,50L,100L,200L,400L)
rna_names <- paste0("RNAseqLate",rep(c("Ctrl","Mut"),each=7L),1:7)
pc_names <- paste0(rep(c("ctrl","mut"),each=3L),"_M",1:3)

# Sum along successive rows of a matrix, omitting incomplete final groups.
# A full comparison needs two equal arms. Width is in input bins.
aggregate_arms <- function(x, width, n_pairs) {
  x <- as.matrix(x)
  n <- 2L * n_pairs
  take <- seq_len(n * width)
  stopifnot(nrow(x) >= max(take))
  if (width == 1L) return(x[take,,drop=FALSE])
  sums <- vapply(seq_len(ncol(x)),function(j) colSums(matrix(x[take,j],nrow=width)),numeric(n))
  colnames(sums) <- colnames(x)
  sums
}

# A 5hmCG share is meaningful only if every adult library has sufficient
# classified modification on both sides. Preserve eligibility separately.
adult_share <- function(left,right,pools) {
  indices <- which(pools$stage == "adult")
  ratios <- lapply(list(left,right),function(x) {
    mc <- dna_columns(x,pools,"mc")[,indices]
    hmc <- dna_columns(x,pools,"hmc")[,indices]
    total <- mc + hmc
    list(total=total, share=100*hmc/ifelse(total>0,total,NA_real_))
  })
  ok <- rowSums(ratios[[1]]$total < 5 | ratios[[2]]$total < 5) == 0L
  difference <- ratios[[2]]$share - ratios[[1]]$share
  difference[!ok,] <- NA_real_
  response <- difference[,5:8] - difference[,1:4]
  list(share_ok=as.numeric(ok),share=rowMeans(response),share_A=rowMeans(response[,c(1,3)]),
       share_B=rowMeans(response[,c(2,4)]),share_ctrl=rowMeans(difference[,1:4]))
}

# RNA measurements are coverage per 25 kb at the TMM effective library
# size. PC1 data are matched by the complete interval, with missing bins kept.
broad_inputs <- function(chr, n, rna, library_sizes, pc) {
  stopifnot(identical(library_sizes$sample,rna_names))
  counts <- rna[chrom == chr][order(start)][seq_len(n)]
  stopifnot(all(counts$start == (seq_len(n)-1L) * 25000L),all(counts$end - counts$start == 25000L))
  keys <- c("chrom","start","end")
  m <- pc[chrom == chr,c(keys,pc_names),with=FALSE]
  stopifnot(!anyDuplicated(m,by=keys))
  joint <- merge(counts,m,by=keys,all.x=TRUE)
  stopifnot(all(joint$start == counts$start))
  normalized <- sweep(as.matrix(joint[, ..rna_names]) * 1e6,2L,library_sizes$effective,"/")
  list(rna=normalized,pc=as.matrix(joint[, ..pc_names]))
}

# The 25 kb records were contiguous in the source array. Preserve its
# order of double additions. Extended-precision column sums can turn a
# zero PC1 change into a signed residual and affect ranks when values tie.
# The only possible input counts per arm are 1, 2, 4, 8 or 16.
mean_25kb <- function(x, unit, n_pairs) {
  stopifnot(unit %in% c(1L,2L,4L,8L,16L))
  offset <- (seq_len(n_pairs * 2L) - 1L) * unit
  bins <- lapply(seq_len(unit), function(i) x[offset + i,,drop=FALSE])
  if (unit < 8L) return(Reduce("+", bins) / unit)
  if (unit == 16L) bins <- Map("+", bins[1:8], bins[9:16])
  first <- (bins[[1]]+bins[[2]]) + (bins[[3]]+bins[[4]])
  second <- (bins[[5]]+bins[[6]]) + (bins[[7]]+bins[[8]])
  (first + second) / unit
}

# In the broad comparison average over 25 kb bins before taking log2 RNA.
# The first group contains RNA replicates 1,2,4,6 and Hi-C replicates 1,2.
broad_responses <- function(inputs,w,n_pairs,include) {
  variables <- list(rna = c(1L,2L,4L,6L),pc = c(1L,2L))
  unit <- w %/% 25L
  ans <- list()
  for (k in names(variables)) {
    x <- mean_25kb(inputs[[k]],unit,n_pairs)
    if (k == "rna") x <- log2(.10 + x)
    n <- ncol(x) %/% 2L
    groups <- list(full=seq_len(n), A=variables[[k]], B=setdiff(seq_len(n),variables[[k]]))
    for (tag in names(groups)) {
      group <- groups[[tag]]
      l <- (2L * which(include)) - 1L
      r <- l + 1L
      # Sum in registered order using double at each addition. The
      # extended-precision rowMeans implementation can turn a small
      # recorded residual into an exact zero and change tied ranks.
      average <- function(ids) Reduce("+",lapply(ids,function(i) x[,i])) / length(ids)
      ctrl <- average(group)
      mut <- average(group+n)
      effect <- mut - ctrl
      suffix <- if (tag == "full") "" else paste0("_",tag)
      name <- paste0(k,suffix)
      baseline <- paste0(name,if (tag == "full") "_ctrl" else "ctrl")
      ans[[name]] <- effect[r] - effect[l]
      ans[[baseline]] <- ctrl[r] - ctrl[l]
      ans[[paste0(baseline,"mean")]] <- (ctrl[l] + ctrl[r])/2
      if (tag == "full") ans[[paste0(k,"_broad")]] <- (effect[r] + effect[l])/2
    }
  }
  ans$pc_complete <- as.numeric(is.finite(ans$pc))
  ans
}
grid_file <- function(directory, chr, width) file.path(directory,"grid",paste0(chr,"_",width,"kb.rds"))
read_grid <- function(directory,width,historical = FALSE,columns = NULL) {
  parts <- lapply(chromosomes_mm10, function(chr) {
    x <- readRDS(grid_file(directory,chr,width))
    setDT(x)
    x <- select_split(x,historical)
    if (!is.null(columns)) x <- x[,intersect(names(x),columns),with=FALSE]
    x
  })
  rbindlist(parts,fill=TRUE)
}
