# 65_gst_runs/section_65ga08_region_counts.R
# How many GST fragments fall in each age-specific peak or gene body?
# Unit    One autosomal fragment and one interval in one library.
# Inputs  66n1 fragments, 65ga02 depth, 65gy01 interval sets, 65p05 and 65p06b.
# Outputs 65_gst_runs/tables/ feb_windows.rds, gene_windows.rds,
#         fragments/{set}_{rule}.rds, interval_totals.tsv and bap1_midpoints.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_runs/section_65ga08_region_counts.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_runs/input_tables.R")
source("66_noncg/GST_fragments.R")
source("65_gst_runs/fragment_sets.R")
dir.create(file.path(run_tables,"fragments"),showWarnings=FALSE)
lib <- read_gst("library_size.tsv")
peaks <- as.data.frame(readRDS("66_noncg/tables/legacy56/dmr_assignments.rds")$peaks)
ordered <- readRDS("65_methylation_panels/tables/quadrant_members.rds")$ordered_mc
rules <- c(q0=0L,q15=15L,q30u=30L)
sets <- c("feb","adult","p13","p12","union","genes")
core <- data.frame(region=c("core","left","right"),a=c(31254032L,31243400L,31257400L),
                   b=c(31256791L,31253400L,31267400L))

# 1. The February windows are already in order of their FDR.
# Preserve the original zero-based row ID even when removing chrX or
# a noncanonical contig. The gene analysis takes one lowest-q 5mCG
# interval per symbol, preserving input order at ties before selection.
feb <- peaks %>% filter(Chr %in% autosomes) %>%
  transmute(peak_id=input_row-1L,chrom=Chr,a=Start-1L,b=End,Conc,Conc_mut,Conc_ctrl,
            Fold,p.value,FDR,annotation,distanceToTSS,SYMBOL,geneStart,geneEnd,geneStrand)
stopifnot(all(feb$b-feb$a==peaks$width[feb$peak_id+1L]))
genes <- ordered %>% arrange(q) %>% distinct(gene,.keep_all=TRUE) %>%
   filter(chrom %in% autosomes) %>% transmute(chrom,a=start,b=end,gene,mod_difference=diff,q,
     meth_status=case_when(q>=threshold ~ "Not Significant",diff>0 ~ "mC Hyper",TRUE ~ "mC Hypo"))
print(table(genes$meth_status))
saveRDS(feb,file.path(run_tables,"feb_windows.rds"))
saveRDS(genes,file.path(run_tables,"gene_windows.rds"))
regions <- setNames(lapply(sets,gst_region),sets)
print(vapply(regions,nrow,1L))

# 2. Check the first library and one observed interval before counting
# the five peak sets. At a gene count only the midpoint of a unique
# pair, not every interval it touches. Include a separate computation
# restoring the final GTF base to the original gene-body intervals.
h5 <- reticulate::import("h5py",convert=FALSE)
input <- h5$File(lib$h5[1],"r")
chr <- feb$chrom[1]
fr <- read_fragment_group(input,chr)
input$close()
s <- fr$start
e <- s+fr$length
passing <- fr$mapq>=15
i <- which(passing & s<feb$b[1] & e>feb$a[1])
print(feb[1,1:7])
print(head(data.frame(start0=s[i],end=e[i],quality=fr$mapq[i],unique=fr$unique[i])))
stopifnot(length(i)==overlap_totals(s[passing],e[passing],feb$a[1],feb$b[1]))

# 3. A genomic row is identified by its original position in the
# corresponding interval table. Preserve disjoint queries in that order.
ids <- lapply(regions,function(x) split(seq_len(nrow(x)),x$chrom))
plans <- list(feb=names(rules),adult=c("q15","q30u"),p13=c("q15","q30u"),
              p12=c("q15","q30u"),union=c("q15","q30u"),genes=c("q30u","restored"))
empty <- lapply(sets,function(set) {
  matrix(0L,nrow(regions[[set]]),length(plans[[set]]),dimnames=list(NULL,plans[[set]]))
})
names(empty) <- sets
measure_library <- function(i) {
  f <- h5$File(lib$h5[i],"r")
  on.exit(f$close())
  result <- empty
  total <- union_hits <- setNames(numeric(length(rules)),names(rules))
  for (chr in autosomes) {
    z <- read_fragment_group(f,chr)
    if (chr=="chr14") {
      good <- z$mapq>=30L
      mid <- z$start[good]+z$length[good]%/%2L
      depth <- midpoint_totals(mid,core$a,core$b)
    }
    for (name in names(rules)) {
      use <- z$mapq>=rules[name]
      if (name=="q30u") use <- use & z$unique
      s <- z$start[use]
      e <- s+z$length[use]
      total[name] <- total[name]+length(s)
      sorted_end <- sort.int(e,method="radix")
      stopifnot(!is.unsorted(s))
      for (set in setdiff(sets,"genes")) {
        if (!name %in% plans[[set]]) next
        j <- ids[[set]][[chr]]
        d <- regions[[set]]
        # First count starts before the right edge, then subtract
        # ends at or before the left edge. A book-ended pair misses.
        result[[set]][j,name] <- findInterval(d$b[j],s,left.open=TRUE)-
                                    findInterval(d$a[j],sorted_end)
      }
      index <- ids$feb[[chr]]
      hit <- in_union(s,e,feb$a[index],feb$b[index])
      union_hits[name] <- union_hits[name]+sum(hit)
      if (name=="q30u") {
        j <- ids$genes[[chr]]
        mid <- s+z$length[use]%/%2L
        result$genes[j,"q30u"] <- midpoint_totals(mid,genes$a[j],genes$b[j])
        result$genes[j,"restored"] <- midpoint_totals(mid,genes$a[j],genes$b[j]+1L)
      }
    }
  }
  stopifnot(all(total==unlist(lib[i,c("frag_all","frag_q15","frag_q30u")],use.names=FALSE)))
  # The original FRiP proxy sums overlaps. Also show the actual
  # number of fragments outside the union for the denominator check.
  check <- data.frame(track=lib$track[i],rule=names(rules),fragments=total,
     summed_overlaps=colSums(result$feb),any_hit=union_hits,
     repeated=colSums(result$feb)-union_hits,outside=total-union_hits)
  stopifnot(all(check$repeated>=0))
  list(counts=result,report=check,core=data.frame(lib[i,c("track","stage","genotype","batch")],
        core=depth[1],flank=sum(depth[-1])))
}
measurements <- vector("list",nrow(lib))
for (i in seq_len(nrow(lib))) {
  measurements[[i]] <- measure_library(i)
  cat(i,lib$track[i],"adult q15 overlaps",sum(measurements[[i]]$counts$adult[,"q15"]),"\n")
  if (i%%5L==0) invisible(gc())
}

# 4. Store the interval key separately from the exact integer matrix.
# The same read counts can now support several normalization choices.
for (set in sets) for (filter in plans[[set]]) {
  matrix <- do.call(cbind,lapply(measurements,function(m) m$counts[[set]][,filter]))
  colnames(matrix) <- lib$track
  stopifnot(all(matrix>=0L),is.integer(matrix))
  saveRDS(matrix,file.path(run_tables,"fragments",paste0(set,"_",filter,".rds")))
}
totals <- bind_rows(lapply(measurements,function(m) m$report))
print(totals %>% group_by(rule) %>% summarise(total=sum(fragments),
      overlaps=sum(summed_overlaps),repeated=sum(repeated),.groups="drop"))
write_precise(totals,file.path(run_tables,"interval_totals.tsv"))
write_precise(bind_rows(lapply(measurements,function(m) m$core)),file.path(run_tables,"bap1_midpoints.tsv"))
cat("Saved all count matrices in",run_tables,"\n")
