# 97_explanations/section_97ex07_four_peak_groups.R
# Does the H2AK119ub comparison depend on distance from accessible centers?
# Unit    A control H3K27ac peak, matched within a date split and DNA fold.
# Inputs  80m selection dates, 81d peak masks and measured DNA, 82a
#         rotations and 82d weights for the four control-adjusted groups.
# Outputs 97_explanations/tables/peak_{selection.tsv.gz,rotations.tsv,
#         pairs.tsv,contrasts.tsv}.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex07_four_peak_groups.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_explanations/tables"
selected <- "81_joint_sites/selected"
panel <- readRDS(file.path(selected,"panel.rds"))
masks <- readRDS(file.path(selected,"support.rds"))
calls <- readRDS("80_discordance/tables/selections.rds")
rotations <- read.delim("82_spatial_matches/tables/rotations.tsv")
weights <- readRDS("82_spatial_matches/fits/main_group/w.rds")
bands <- c("core","mid","outer")
large <- .5
small <- .15

# 1. U requires an increase in H2AK119ub with almost no H3K27ac
# change. A requires a loss of H3K27ac with almost no H2AK119ub
# change. Neither and both complete the comparison. Selection uses
# the two full peak signals, while DNA is centered on an ATAC midpoint.
peaks <- panel %>% filter(panel=="element") %>%
    dplyr::select(row,ref,chrom,start,end,center,n_atac) %>%
    left_join(masks[c("row","main")],by="row",relationship="one-to-one")
choices <- calls %>% filter(split %in% rotations$split) %>%
   transmute(split,ref,sel_ub,sel_ac,group=case_when(
      sel_ub>=large & sel_ac<= -large~"both",
      sel_ub>=large & abs(sel_ac)<small~"U",
      abs(sel_ub)<small & sel_ac<= -large~"A",
      abs(sel_ub)<small & abs(sel_ac)<small~"neither",TRUE~"outside")) %>%
   left_join(peaks,by="ref",relationship="many-to-one")
print(with(choices,table(main,group)))
write_precise(choices,file.path(out,"peak_selection.tsv.gz"))

# 2. Each marked position can contribute to several of the overlapping
# date assignments. Verify which observations can carry weight before
# using those fitted weights in a different spatial band.
tests <- weights %>% filter(model=="control") %>% mutate(split=rotations$split[rot+1L])
included <- choices %>% filter(main,group!="outside")
key <- c("split","row","group")
lost <- anti_join(included,tests,by=key)
extra <- anti_join(tests,included,by=key)
if (nrow(lost)+nrow(extra)) {
  print(list(lost=head(lost),extra=head(extra)))
  stop("Update the matching in 82d if the selection changes")
}
stopifnot(!anyDuplicated(tests[c("row","rot","fold")]),all(tests$w>0))

# 3. Fold 0 uses controls from batch 1 for fitting. In this instance
# measure DNA in the batch 2 female pair. Compare the two weighted
# means directly, retaining the same weight for a peak in each band.
first <- filter(tests,rot==0,fold==0,group=="A")
core <- readRDS(file.path(selected,"dna_core.rds"))
i <- match(first$row,core$row)
print(head(data.frame(first[c("row","w")],core[i,c("nCG","T9","T13")])))
print(weighted.mean(core$T13[i]-core$T9[i],first$w))

# 4. Average the repeated allocations within a biological pair. The
# four sex-by-batch adult pairs then receive equal weight. Testing
# both response categories in each background identifies the interaction.
measured <- list()
for (band in bands) {
  x <- readRDS(file.path(selected,paste0("dna_",band,".rds")))
  where <- match(tests$row,x$row)
  stopifnot(!anyNA(where),!anyDuplicated(x$row))
  for (j in 0:3) {
    pair <- c("F1","F2","M1","M2")[j+1L]
    y <- x[[paste0("T",12+j)]][where]-x[[paste0("T",8+j)]][where]
    z <- tests %>% mutate(change=y) %>% filter(fold!=j%%2L) %>%
         group_by(split,rot,fold,group) %>% summarise(peaks=n(),mass=sum(w),
                 effect=weighted.mean(change,w),.groups="drop")
    measured[[paste(band,pair)]] <- data.frame(z,band,pair)
  }
}
repeats <- bind_rows(measured)
stopifnot(max(abs(repeats$mass-1))<1e-7,all(is.finite(repeats$effect)))
pairs <- repeats %>% group_by(band,pair,group) %>%
   summarise(rotations=n(),effect=mean(effect),.groups="drop") %>%
   tidyr::pivot_wider(names_from=group,values_from=effect) %>%
   mutate(A_vs_neither=A-neither,both_vs_U=both-U,
          U_vs_neither=U-neither,both_vs_A=both-A,interaction=both_vs_U-A_vs_neither)
stopifnot(!anyNA(pairs),all(pairs$rotations==nrow(rotations)))
contrasts <- pairs %>% group_by(band) %>%
   summarise(across(c(neither,U,A,both,A_vs_neither,both_vs_U,U_vs_neither,both_vs_A,interaction),mean),
             .groups="drop")
print(as.data.frame(contrasts))
write_precise(repeats,file.path(out,"peak_rotations.tsv"))
write_precise(pairs,file.path(out,"peak_pairs.tsv"))
write_precise(contrasts,file.path(out,"peak_contrasts.tsv"))
cat("Saved adult mutant-minus-control total modification changes in points in",out,"\n")
