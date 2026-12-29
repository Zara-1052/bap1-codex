# 97_explanations/section_97ex14_external_deletion.R
# Where does modified CG fall in the external cerebellar Dnmt3a comparison?
# Unit    One observed CpG dyad per Gabel library and developmental screen.
# Inputs  59dn01 mapped strand counts and screen labels. These four
#         libraries represent a different experiment from the Bap1 pools.
# Outputs 97_explanations/tables/deletion_{chromosomes,screens,means}.tsv.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex14_external_deletion.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("59_cerebellar_dnmt/cerebellar_profiles.R")
out <- "97_explanations/tables"
inputs <- read.delim(file.path(dnmt_tables,"inputs.tsv"))
libraries <- c("flox1","flox2","deletion1","deletion2")
groups <- c("gain","stable","gain_KR","gain_Aclow")
screens <- c("11","12","21","22")
print(inputs[match(libraries,inputs$label),c("label","sample")])

# 1. The 500 bp regions were screened in separate laboratory controls.
# Normal gain means at least 20 points and stable means within five
# points. KR and Aclow use the disjoint Bap1 chromatin definitions
# before any H2AK119ub match. The external tissue is whole cerebellum.
one <- dnmt_panel("chr19")
i <- which(dnmt_member(one$tags,"gain","11") &
        rowSums(one$g[,"flox1",,"n"])>0)[1L]
print(one$pos[i])
print(one$g[i,libraries,,])

# 2. Use a measured strand even when the other has no reads. Give
# two observed strands equal weight, then all observed dyads equal
# weight. This allows different covered positions in each library.
sum_observed <- function(chr) {
  z <- dnmt_panel(chr)
  stopifnot(all(libraries %in% dimnames(z$g)[[2]]),!anyDuplicated(z$pos))
  keep <- list()
  for (group in groups) for (screen in screens)
    keep[[paste(group,screen)]] <- dnmt_member(z$tags,group,screen)
  records <- list()
  for (sample in libraries) {
    n <- z$g[,sample,,"n"]
    m <- z$g[,sample,,"m"]
    observed <- rowSums(n>0)
    rate <- rowMeans(100*m/n,na.rm=TRUE)
    stopifnot(all(is.finite(rate)==(observed>0)))
    for (group in groups) for (screen in screens) {
      use <- keep[[paste(group,screen)]] & observed>0
      records[[length(records)+1L]] <- data.frame(chr,sample,group,screen,dyads=sum(use),
               both=sum(observed[use]==2L),total=sum(rate[use]))
    }
  }
  bind_rows(records)
}
counts <- bind_rows(lapply(paste0("chr",1:19),sum_observed))
measured <- counts %>% group_by(sample,group,screen) %>%
   summarise(dyads=sum(dyads),both=sum(both),modified_pct=sum(total)/dyads,.groups="drop")
stopifnot(all(measured$dyads>0),all(table(measured$sample,measured$group)==length(screens)))
print(filter(measured,screen=="11"))
write_precise(counts,file.path(out,"deletion_chromosomes.tsv"))
write_precise(measured,file.path(out,"deletion_screens.tsv"))

# 3. The four screens overlap. Give each measurement of a library
# equal weight. Then give both libraries of each genotype equal weight.
averages <- measured %>% group_by(group,sample) %>% summarise(level=mean(modified_pct),.groups="drop") %>%
   tidyr::pivot_wider(names_from=sample,values_from=level) %>%
   mutate(control=(flox1+flox2)/2,deletion=(deletion1+deletion2)/2,difference=deletion-control)
print(as.data.frame(averages))
write_precise(averages,file.path(out,"deletion_means.tsv"))
cat("Saved the external deletion contrasts in",out,"\n")
