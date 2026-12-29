# 56_mixtures/section_56mx05_marked_windows.R
# Do two sets of normally gaining regions show opposite changes in total modified CG?
# Unit: a CpG assigned by its forward C to a single 500 bp window on mm10.
# Inputs: 45l windows and chromatin, 56h laboratory and public totals, 56e class counts.
# Outputs: 56_mixtures/tables/tile_inputs.rds, class_amounts_*.rds,
# marker_selections.tsv and class_coverage.tsv.
# Working directory: research/R
# Rscript 56_mixtures/section_56mx05_marked_windows.R

suppressPackageStartupMessages(library(dplyr))
source("56_mixtures/window_inputs.R")
windows <- readRDS("45_acquisition/tables/windows.rds")
panel <- paired_panel()
large <- readRDS("45_acquisition/tables/panel.rds")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
classes <- reference_twelve()
roster <- read.delim("45_acquisition/tables/libraries.tsv")

# 1. Keep the same units in the chromatin, laboratory and reference
# data. A forward C at the last base of a window belongs to that window.
secondary <- c("k4_d0","k4_d1","ring_extra_d","ac_d0","ac_d1","ac_d2")
stopifnot(identical(large$chrom,windows$chrom),identical(large$start,windows$start),
          !anyDuplicated(windows[c("chrom","start")]),min(windows$n)>=5L)
# ring_extra_d already occurs in the reduced window table. Check
# agreement before copying the extended fields to their unique names.
for (key in intersect(secondary,names(windows)))
  stopifnot(identical(windows[[key]],large[[key]]))
windows[secondary] <- large[secondary]
stopifnot(!anyDuplicated(names(windows)))
row <- rep(seq_len(nrow(windows)),windows$n)
stopifnot(length(row)==length(panel$pos),all(autosomes[panel$chrom]==windows$chrom[row]),
          all(panel$region==windows$start[row]),all(panel$pos%/%500L*500L==panel$region))
sites <- data.frame(chrom=panel$chrom,pos=panel$pos,window=row)
print(head(sites))

# 2. For each mark require at least ten pooled fragments. A response
# greater than 0.5 log2 units in both K4me3 and RING1B defines one arm.
# A response below -0.5 in K27ac defines the other. All three are
# measured responses to genotype, not independent treatment assignments.
k <- windows$k4_d>.5 & windows$k4_pool>=10
r <- windows$ring_d>.5 & windows$ring_pool>=10
a <- windows$ac_d< -.5 & windows$ac_pool>=10
stopifnot(all((k & r)==windows$flag_both),all(a==windows$flag_ac_loss))
selections <- bind_rows(lapply(age_screens,function(screen) {
  gain <- windows[[paste0("gain",screen)]]
  loss <- windows[[paste0("loss",screen)]]
  same <- marker_membership(windows,screen,design="shared")
  separate <- marker_membership(windows,screen)
  stopifnot(all(gain[row]==panel_mask(panel,"gain",screen)),all(loss[row]==panel_mask(panel,"loss",screen)),
      all(same[row,1]==panel_mask(panel,"gain_both",screen)),all(same[row,2]==panel_mask(panel,"gain_ac_loss",screen)),
      all(rowSums(separate)<=1))
  data.frame(screen,gain=sum(gain),loss=sum(loss),both=sum(same[,1]),ac_loss=sum(same[,2]),
       intersection=sum(rowSums(same)==2),K4_RING=sum(separate[,1]),ac_only=sum(separate[,2]))
}))
print(selections)
write_precise(selections,file.path(mixture_folder,"marker_selections.tsv"))

# 3. The original He dyad series combined strand counts before
# division. Its threshold is three calls in each of four mice.
# The nanopore series instead averages two strands in each mouse.
lab <- panel$lab[,,"T"]
stopifnot(all(is.finite(lab)),identical(colnames(lab),roster$sample_id),all(roster$offset==0:15))
colnames(lab) <- mature_libraries
wgbs <- seq(1,8,2)
supported <- panel$exact & minimum_count(panel$depth[,wgbs])>=3L
he <- panel$he[,wgbs]
reference <- cbind(he7=(he[,1]+he[,2])/2,he79=(he[,3]+he[,4])/2)
reference[!supported,] <- NA_real_
pore <- rowMeans(nano_percent(paired_calls("nano")))
pore[!panel$nano_main] <- NA_real_
reference <- cbind(reference,nano=pore)
print(colSums(is.finite(reference)))
saveRDS(list(windows=windows,sites=sites,lab=lab,external=reference,roster=roster),
         file.path(mixture_folder,"tile_inputs.rds"))

# 4. Within each reference class sum counts across observed sides
# and nuclei first. Compare the two source halves separately later.
# Missing dyads remain missing when neither strand has a read.
class_amounts <- function(half) {
  total <- depth <- matrix(0L,nrow(sites),length(classes),dimnames=list(NULL,classes))
  for (name in classes) {
    counts <- class_calls(name,half)
    total[,name] <- counts[,1,1]+counts[,2,1]
    depth[,name] <- counts[,1,2]+counts[,2,2]
  }
  level <- 100*total/depth
  stopifnot(all(total<=depth),all(total>=0),all(is.finite(level)==(depth>0)))
  saveRDS(list(total=total,depth=depth),file.path(mixture_folder,paste0("class_amounts_",half,".rds")))
  data.frame(half,category=classes,sites=colSums(depth>0),calls=colSums(depth),modified=colSums(total),
             row.names=NULL)
}
halves <- parallel::mclapply(class_halves,class_amounts,mc.cores=workers)
bad <- which(!vapply(halves,is.data.frame,TRUE))
if (length(bad)) stop(halves[[bad[1]]])
coverage <- bind_rows(halves)
print(filter(coverage,half=="all"))
write_precise(coverage,file.path(mixture_folder,"class_coverage.tsv"))
cat(nrow(windows),"windows in",mixture_folder,"\n")
