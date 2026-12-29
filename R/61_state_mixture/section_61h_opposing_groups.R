# 61_state_mixture/section_61h_opposing_groups.R
# Which DNA and histone groups motivate testing the opposite of an early-state shift?
# Unit: an atlas element paired with one nominated DNA tile and its held-out measurements.
# Inputs: 45l source tiles and 61a,b,d sites, counts and assignments.
# Outputs: 61_state_mixture/tables/source_panel_check.tsv, opposite_leverage.tsv.gz.
# Working directory: research/R
# Rscript 61_state_mixture/section_61h_opposing_groups.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/library_effects.R")
out <- "61_state_mixture/tables"
tiles <- readRDS("45_acquisition/tables/windows.rds")
elements <- readRDS(file.path(out,"elements.rds"))
panels <- readRDS(file.path(out,"panels.rds"))
counts <- bulk_counts()
data.table::setDTthreads(1L)

# 1. Reconstruct the marks before using any selected population. Pool counts
# have a minimum of ten. Changes are log2 differences of mean fragment CPM.
k4 <- tiles$k4_d>.5 & tiles$k4_pool>=10L
ring <- tiles$ring_d>.5 & tiles$ring_pool>=10L
marks <- list(both=k4 & ring,acloss=tiles$ac_d<(-.5) & tiles$ac_pool>=10L,neither=!k4 & !ring)
stopifnot(all(tiles$flag_both==marks$both),all(tiles$flag_neither==marks$neither),
          all(tiles$flag_ac_loss==marks$acloss))
locus <- match(tiles$cre_order,elements$order)
stopifnot(all(elements$chrom[locus]==tiles$chrom),all(elements$clean[locus]),
          all(abs(elements$center[locus]-tiles$center)==tiles$cre_distance))
anchor <- elements$clear & elements$away
relative <- sweep(counts,2,colMeans(counts[anchor,]),"/")

# 2. The assigned screen selects a tile. The other DNA pools supply the
# descriptive response. Keep the closest source, then break ties by center.
groups <- leverage <- list()
for (code in c("11","22")) {
  change <- tiles[[paste0("screen",code)]]
  stopifnot(all(tiles[[paste0("gain",code)]]==(change>=20)),
            all(tiles[[paste0("loss",code)]]==(change<= -20)))
  use <- which(abs(change)>=20 & elements$clear[locus] & tiles$cre_distance<=250L)
  use <- use[order(tiles$cre_distance[use],tiles$center[use],method="radix")]
  use <- use[!duplicated(tiles$cre_order[use])]
  members <- list()
  for (direction in c("G","L")) for (mark in names(marks)) {
    group <- paste(direction,mark,sep="_")
    yes <- if (direction=="G") change>0 else change<0
    rows <- use[yes[use] & marks[[mark]][use]]
    i <- locus[rows]
    panel <- panels[panels$mode=="main" & panels$split==code & panels$name==group,]
    stopifnot(nrow(panel)==1L,all(sort(i)-1L==panel$ordered_ids[[1]]))
    members[[group]] <- i
    groups[[length(groups)+1L]] <- data.frame(group=group,split=code,n=length(i),
      distal=sum(tiles$distal[rows]),ring_calls=sum(tiles$ring_gain[rows]),
      normal=mean(tiles[[paste0("total_normal",code)]][rows]),
      adult=mean(tiles[[paste0("total_adult",code)]][rows]),
      interaction=mean(tiles[[paste0("total_interaction",code)]][rows]),
      control=mean(relative[i,!mutant]),mutant=mean(relative[i,mutant]))
  }

  # 3. This comparison arose after seeing the separate effects. Compare groups
  # where both marks rise despite normal CG loss versus H3K27ac loss at normal
  # CG gains. Removing one element changes a group's total by one minus its share.
  # The changed number of sites is common to genotypes and cancels in the effect.
  first <- members$L_both
  second <- members$G_acloss
  ratio <- log2(colMeans(counts[first,]))-log2(colMeans(counts[second,]))
  all_sites <- library_effect(ratio)
  for (group in c("L_both","G_acloss")) {
    i <- members[[group]]
    shares <- sweep(counts[i,],2,colSums(counts[i,]),"/")
    shift <- log2(1-shares)
    omit <- sweep(if (group=="L_both") shift else -shift,2,ratio,"+")
    leverage[[length(leverage)+1L]] <- data.frame(split=code,group=group,cre=i-1L,
      ref_order=elements$order[i],chrom=elements$chrom[i],center=elements$center[i],
      control_share=rowMeans(shares[,!mutant]),mutant_share=rowMeans(shares[,mutant]),
      with_all=all_sites$effect,without=library_effect(omit,exact=FALSE)$effect)
  }
}
groups <- do.call(rbind,groups)
leverage <- do.call(rbind,leverage)
print(groups)
print(aggregate(without~group+split,leverage,range))
write_precise(groups,file.path(out,"source_panel_check.tsv"))
write_precise(leverage,file.path(out,"opposite_leverage.tsv.gz"))
cat(nrow(leverage),"single-element omissions saved to",out,"\n")
