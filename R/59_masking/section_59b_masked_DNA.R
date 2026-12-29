# 59_masking/section_59b_masked_DNA.R
# How much of the regional DNA measurement comes from masked positions?
# Unit: a measured CG within a summit interval, then one percentage per pool.
# Inputs: 59a centers and visibility, 01b/c common dyads and counts, 46h DNA definitions.
# Outputs: 59_masking/grids/chr*.rds, tables/locus_mask.rds and partition.tsv
# Working directory: research/R
# Rscript 59_masking/section_59b_masked_DNA.R

suppressPackageStartupMessages(library(dplyr))
source("59_masking/mask_inputs.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
centers <- readRDS(file.path(mask_tables,"centers.rds"))
dir.create(file.path(mask_root,"grids"),showWarnings=FALSE)
pools <- dna_pools()
zones <- c("core","near","flank")
print(pools[c("sample_id","stage","condition","sex","batch")])

# 1. Use the same raw DNA denominator in all four grids. For each
# pool retain 5mCG, 5hmCG and total modification separately. Total
# can exceed the sum because some modified calls have unknown type.
measure_summits <- function(chr) {
  sites <- mask_sites(chr)
  raw <- common_dyads(chr,pools)
  stopifnot(identical(raw$pos,sites$pos))
  values <- lapply(raw$counts,function(count) count/raw$depth*100)
  marks <- do.call(cbind,unname(values))[,as.vector(t(matrix(1:48,nrow=16L)))]
  colnames(marks) <- lab_fields(pools)
  rm(raw,values)
  i <- which(centers$chrom==chr)
  summit <- centers$center[i]
  counts <- signals <- list()
  for (rule in visibility_sets) {
    keep <- sites[[rule]]
    # 2. Give each qualifying dyad equal weight within an interval,
    # retaining NA for an empty window. As in 46h, the near interval
    # includes the core, and the two flank arms share one denominator.
    result <- summit_means(sites$pos[keep],marks[keep, ,drop=FALSE],summit)
    counts[[rule]] <- result$n[,zones,drop=FALSE]
    signals[[rule]] <- result$percent[,zones, ,drop=FALSE]
    stopifnot(all((counts[[rule]]>0)==apply(is.finite(signals[[rule]]),1:2,all)))
  }
  stopifnot(all(counts$all==counts$unmasked+counts$masked),
            all(counts$flanks75<=counts$unmasked))
  if (chr=="chr1") {
    one <- which(counts$masked[,"core"]>0 & counts$unmasked[,"core"]>0)[1]
    print(centers[i[one],c("source","row","chrom","center","summit_unmasked")])
    print(do.call(rbind,lapply(visibility_sets,function(rule)
       data.frame(rule,n=counts[[rule]][one,"core"],t(signals[[rule]][one,"core",1:3]),row.names=NULL))))
  }

  # 3. The visible and masked subsets partition the measured sites.
  # Reconstruct each full sum from counts and stored single-precision
  # means. An empty component contributes zero total and no sites.
  diagnostics <- list()
  for (zone in zones) {
    amount <- function(rule) {
      x <- signals[[rule]][,zone, ]
      x[is.na(x)] <- 0
      x*counts[[rule]][,zone]
    }
    a <- amount("all")
    b <- amount("unmasked")+amount("masked")
    error <- abs(a-b)
    failures <- which(error>.002+1e-6*abs(b),arr.ind=TRUE)
    if (nrow(failures)) {
      print(centers[i[failures[1,1]], ])
      stop(chr," ",zone," ",colnames(a)[failures[1,2]]," totals differ")
    }
    diagnostics[[zone]] <- data.frame(chrom=chr,zone,comparisons=length(error),max_abs=max(error))
  }
  saveRDS(list(id=i-1L,fields=colnames(marks),estimates=signals),
          file.path(mask_root,"grids",paste0(chr,".rds")))
  support <- do.call(cbind,unname(lapply(visibility_sets,function(rule) {
    q <- counts[[rule]]
    colnames(q) <- paste0(zones,"_",rule)
    q
  })))
  cat(chr,length(i),"summits and",sum(counts$all[,"core"]),"core occurrences\n")
  list(rows=i,counts=support,checks=bind_rows(diagnostics))
}
parts <- parallel::mclapply(autosomes,measure_summits,mc.cores=workers,mc.preschedule=FALSE)
failed <- !vapply(parts,is.list,TRUE)
if (any(failed)) stop(autosomes[which(failed)[1]]," ",parts[which(failed)[1]])
rows <- unlist(lapply(parts,"[[","rows"),use.names=FALSE)
n <- do.call(rbind,lapply(parts,"[[","counts"))
loci <- data.frame(centers,n[order(rows), ],row.names=NULL)
checks <- bind_rows(lapply(parts,"[[","checks"))
print(checks %>% group_by(zone) %>% summarise(cells=sum(comparisons),largest_error=max(max_abs)))
saveRDS(loci,file.path(mask_tables,"locus_mask.rds"))
write_precise(checks,file.path(mask_tables,"partition.tsv"))
cat("Saved",nrow(loci),"summit rows and matched DNA values under",mask_root,"\n")
