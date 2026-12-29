# 61_state_mixture/section_61g_recurrence.R
# Do the ratios reflect a repeated direction across sites in both collections?
# Unit: an element or a genomic block. Chromosome omissions vary genomic representation.
# Inputs: 61a coordinates, 61b insertions, 61d membership, 61e estimates and lab assignments.
# Outputs: 61_state_mixture/tables/{element_signs,regional_counts,recurrence}.tsv.
# Working directory: research/R
# Rscript 61_state_mixture/section_61g_recurrence.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/region_sensitivity.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
mapping <- readRDS(file.path(out,"source_mapping.rds"))
panels <- readRDS(file.path(out,"panels.rds"))
tiles <- readRDS("45_acquisition/tables/windows.rds")
ring <- readRDS("45_acquisition/tables/ring_early_only.rds")
contrasts <- read.delim(file.path(out,"contrasts.tsv.gz"))
counts <- bulk_counts()
comparisons <- target_pairs[c(1,3,5,2,4,6)]
data.table::setDTthreads(1L)

# 1. Use the mean shifted insertion count away from all nominations in each
# preparation. Look first at the 69 RING1B gains and their matched comparison.
anchor <- eligible_sites(elements,"main")$anchor
signal <- sweep(counts,2,colMeans(counts[anchor,]),"/")
ids_for <- function(code) {
  p <- panels[panels$mode=="main" & panels$split==code,]
  setNames(lapply(p$ordered_ids,function(i) i+1L),p$name)
}
first <- ids_for("11")
print(element_signs(first$R_gain,signal,counts))
print(element_signs(first$R_below,signal,counts))

# 2. Separate tile effects outside the tested RING1B peaks and beyond
# 5 kb of every early-only summit. The first test uses original tile overlaps.
far_ring <- logical(nrow(elements))
for (chr in autosomes) {
  i <- which(elements$chrom==chr)
  pos <- elements$center[i]
  peaks <- sort(unique(ring$center[ring$chrom==chr]))
  far_ring[i] <- findInterval(pos+5000L,peaks)==findInterval(pos-5001L,peaks)
}
outside_ring <- function(code) {
  d <- subset(mapping,source=="tiles" & mode=="main" & split==code & kept)
  outside <- function(flag) {
    mask <- logical(nrow(elements))
    mask[d$cre+1L] <- !flag[d$row+1L]
    mask
  }
  list(outside_ring_tested=outside(tiles$ring_tested),
       outside_ring_gain=outside(tiles$ring_gain),far_ring=far_ring)
}
signs <- regions <- list()
for (code in screens) {
  ids <- ids_for(code)
  exclusions <- outside_ring(code)
  for (name in names(ids)) {
    signs[[length(signs)+1L]] <- data.frame(split=code,group=name,element_signs(ids[[name]],signal,counts))
  }
  for (pair in comparisons) {
    i <- ids[[pair[1]]]
    j <- ids[[pair[2]]]
    metadata <- data.frame(split=code,group=pair[1],comparison=pair[2])
    for (width in c(501L,25000L,100000L)) {
      tab <- region_ratio(elements,signal,i,j,width)
      if (width==501L) {
        old <- contrasts[contrasts$mode=="main" & contrasts$split==code &
                         contrasts$assay=="end" & contrasts$name==paste(pair,collapse="__"),]
        stopifnot(nrow(old)==1L,abs(tab$effect-old$effect)<1e-9)
        tab[c("omit_min","omit_max")] <- as.list(leave_one_element(signal,i,j))
      }
      regions[[length(regions)+1L]] <- data.frame(metadata,subset="all",tab)
    }
    if (!startsWith(pair[1],"R")) for (test in names(exclusions)) {
      allowed <- exclusions[[test]]
      a <- i[allowed[i]]
      b <- j[allowed[j]]
      stopifnot(min(length(a),length(b))>=2L)
      regions[[length(regions)+1L]] <- data.frame(metadata,subset=test,region_ratio(elements,signal,a,b))
    }
  }
}
signs <- do.call(rbind,signs)
regions <- do.call(rbind,regions)
write_precise(signs,file.path(out,"element_signs.tsv"))
write_precise(regions,file.path(out,"regional_counts.tsv"))
print(subset(regions,split=="11" & unit==100000L,select=c(group,comparison,effect,lo,hi)))

# 3. Compare recurrence for each direction. These null distributions reassign
# the twelve samples, whereas the confidence limits omit chromosomes.
repeated <- list()
for (code in screens) {
  ids <- ids_for(code)
  for (pair in comparisons) for (sign in c(1,-1)) {
    label <- if (sign==1) "both_up" else "both_down"
    a <- sign_frequency(elements,signal,ids[[pair[1]]],sign)
    b <- sign_frequency(elements,signal,ids[[pair[2]]],sign)
    prior <- subset(signs,split==code & required==0)
    stopifnot(all(c(a$hit,b$hit)==prior[[label]][match(pair,prior$group)]))
    repeated[[length(repeated)+1L]] <- data.frame(split=code,group=pair[1],comparison=pair[2],
        direction=label,compare_frequency(a,b))
  }
}
recurrence <- do.call(rbind,repeated)
print(recurrence[1:6,c("group","direction","count_a","count_b","rate_ratio","ratio_lo","ratio_hi")])
write_precise(recurrence,file.path(out,"recurrence.tsv"))
cat("Saved",nrow(recurrence),"frequency comparisons to",out,"\n")
