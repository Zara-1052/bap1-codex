# 65_histones/01_runs/section_65c4_heterochromatin.R
# Of which adult H2AK119ub regions did 12 percent lose signal?
# Unit    A full or recentered interval, classified before counting gains or losses.
# Inputs  65c report versions, lab control H3K27me3/H3K27ac, ChromHMM state 2 and downloaded BEDs.
# Outputs 65_histones/01_runs/tables/{heterochromatin,hetero_state,loss_definitions,
#         mask_coverage}.tsv, all row flags, invalid starts and absent downloads.
# From research/R in mariner_env run   Rscript 65_histones/01_runs/section_65c4_heterochromatin.R

suppressPackageStartupMessages(library(GenomicRanges))
source("shared/precision.R")
source("64_atac/peak_intervals.R")
folder <- "65_histones/01_runs/tables"
lab <- Sys.getenv("LAB_2","/data2/rs_256")
plots <- Sys.getenv("ATAC_PLOT_INPUTS","/data/rs_256/genomewide_plots")
early <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"early-modality/data/PI/adult")
epi <- file.path(lab,"workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi")
runs <- read.delim(file.path(folder,"run_paths.tsv"))
reports <- setNames(readRDS(file.path(folder,"reports.rds")),runs$review)
labels <- c("adult_ub_full","adult_ub_401_v2","adult_ub_401_v3","adult_ub_401_original")
data.table::setDTthreads(1L)

# 1. Test the data handoff before asking where the losses lie.
# The downloaded BEDs preserve the numerical full-peak coordinates
# but omit a subset of rows. Keep the original class and every ID.
full <- reports$adult_ub_full$data
groups <- c("up","down","invariant")
sets <- setNames(lapply(file.path(early,paste0("K119ub_fullpeak_",groups,".bed")),read_bed),groups)
print(vapply(sets,nrow,integer(1)))
download <- data.frame(full[c("row","chr","start","end","significant","up","down","summit_start")])
download$group <- ifelse(full$up,"up",ifelse(full$down,"down","invariant"))
observed <- unlist(lapply(sets,bed_key),use.names=FALSE)
category <- rep(names(sets),vapply(sets,nrow,integer(1)))
stopifnot(!anyDuplicated(observed))
download$export <- category[match(bed_key(download),observed)]
print(table(download$group,download$export,useNA="ifany"))
missing <- subset(download,is.na(export))
print(table(missing$chr))
write_precise(download,file.path(folder,"download_membership.tsv.gz"))
write_precise(missing,file.path(folder,"missing_download.tsv"))

# 2. A control H3K27me3 peak, a peak without control acetylation,
# and a ChromHMM state 2 interval are distinct biological references.
# Collapse touching and overlapping state calls before summing bases.
me3 <- bed_ranges(read_bed(file.path(epi,"K27me3_ctrl.bed")))
ac <- bed_ranges(read_bed(file.path(epi,"K27ac_ctrl.bed")))
state <- GenomicRanges::reduce(bed_ranges(read_bed(file.path(plots,
                   "251230-Challana-EmissionState2-facultativeheterochromatin.bed"))))
backgrounds <- list(me3=me3,ac=ac,state=state)
sizes <- data.frame(mask=names(backgrounds),n=lengths(backgrounds),
                    bp=vapply(backgrounds,function(x) sum(width(x)),0))
print(sizes)
write_precise(sizes,file.path(folder,"mask_coverage.tsv"))

# 3. The audit attempted to subtract one from each full-peak start
# and stopped on two zeros. It then clipped these rows. The reviewer
# passed both report types straight to a BED reader. Preserve those
# calculations and separately respect the original BED width of the
# full regions and inclusive widths of the summit windows.
invalid <- subset(full,start-1L<0L)
print(invalid)
write_precise(invalid,file.path(folder,"invalid_starts.tsv"))
flags <- function(d,shift) {
  raw <- d[bed_fields]
  raw$start <- pmax(0L,raw$start-shift)
  if (any(raw$end<=raw$start)) stop("Non-positive interval at ",which(raw$end<=raw$start)[1L])
  gr <- bed_ranges(raw)
  chromosomes <- Reduce(union,lapply(c(list(gr),backgrounds),seqlevels))
  seqlevels(gr) <- chromosomes
  seqlevels(me3) <- chromosomes
  seqlevels(ac) <- chromosomes
  seqlevels(state) <- chromosomes
  overlap <- findOverlaps(gr,state,ignore.strand=TRUE)
  i <- queryHits(overlap)
  j <- subjectHits(overlap)
  covered <- width(pintersect(gr[i],state[j],ignore.strand=TRUE))
  by_row <- rowsum(covered,i,reorder=FALSE)
  bp <- numeric(length(gr))
  bp[as.integer(rownames(by_row))] <- by_row[,1L]
  stopifnot(all(bp<=width(gr)))
  data.frame(row=d$row,chrom=raw$chr,start=raw$start,end=raw$end,
    in_me3=countOverlaps(gr,me3)>0L,in_ac=countOverlaps(gr,ac)>0L,
    coverage=bp,fraction=bp/width(gr),up=d$up,down=d$down)
}

# 4. Calculate each relevant conditional proportion. The fraction
# of heterochromatic positions that lose signal has a different
# denominator from the fraction of losses in heterochromatin.
totals <- checks <- states <- assignments <- list()
for (id in labels) for (shift in 0:1) {
  x <- flags(reports[[id]]$data,shift)
  key <- paste(id,shift)
  assignments[[key]] <- data.frame(table=id,subtracted=shift,x)
  reference <- with(x,list(all=rep(TRUE,nrow(x)),me3=in_me3,
                           me3_without_ac=in_me3 & !in_ac,ac=in_ac))
  for (name in names(reference)) {
    rows <- reference[[name]]
    totals[[paste(key,name)]] <- data.frame(table=id,subtracted=shift,definition=name,
          regions=sum(rows),down=sum(x$down[rows]),up=sum(x$up[rows]),
          down_pct=100*mean(x$down[rows]),up_pct=100*mean(x$up[rows]),
          share_of_losses=100*sum(x$down[rows])/sum(x$down))
  }
  m <- x$in_me3
  u <- m & !x$in_ac
  checks[[key]] <- data.frame(table=id,subtracted=shift,regions=nrow(x),down=sum(x$down),
       regions_in_me3=sum(m),down_in_me3=sum(m & x$down),pct_me3_regions_down=100*mean(x$down[m]),
       pct_downs_in_me3=100*mean(m[x$down]),regions_me3_not_ac=sum(u),down_me3_not_ac=sum(u & x$down),
       pct_me3_not_ac_down=100*mean(x$down[u]),up_in_me3=sum(m & x$up))
  for (definition in c("any_overlap","majority")) {
    mask <- if (definition=="majority") x$fraction>=.5 else x$fraction>0
    states[[paste(key,definition)]] <- data.frame(table=id,subtracted=shift,definition,
       regions_in_state2=sum(mask),down_in_state2=sum(mask & x$down),
       pct=100*mean(x$down[mask]),pct_downs_in_state2=100*mean(mask[x$down]))
  }
}
summary <- do.call(rbind,checks)
print(summary[c("table","subtracted","regions","regions_in_me3","down_in_me3","pct_me3_regions_down")])
write_precise(summary,file.path(folder,"heterochromatin.tsv"))
write_precise(do.call(rbind,states),file.path(folder,"hetero_state.tsv"))
write_precise(do.call(rbind,totals),file.path(folder,"loss_definitions.tsv"))
write_precise(do.call(rbind,assignments),file.path(folder,"hetero_membership.tsv.gz"))
cat("Saved release-specific denominators and every assignment in",folder,"\n")
