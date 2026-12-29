# 97_explanations/section_97ex03_preferred_strand.R
# Which strand changes, and how consistently across assays?
# Unit    An oriented dyad in an adult pool, then an atlas dyad × nucleus.
# Inputs  57a EM measurements, 57c scores, 79c matched changes, 56q
#         granule counts by chromosome and eight-base context.
# Outputs 97_explanations/tables/{em_preferred_sites.tsv.gz,em_preferred.tsv,
#         strand_agreement.tsv,atlas_halves.tsv,atlas_orientations.tsv}.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex03_preferred_strand.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_explanations/tables"
em <- readRDS("57_em/tables/paired.rds")
scores <- readRDS("57_em/tables/design.rds")
joint <- readRDS("79_same_sites/tables/per_site.rds")
atlas <- readRDS("56_direction/tables/discordant/granule.rds")
minimum <- 3L
strong <- 2
screens <- c("11","12","21","22")

# 1. In the adult EM assay orient the two sides by their preference
# difference before looking at change. The strong set uses a stricter
# depth threshold than the primary continuous model in 97ex02.
a <- scores[,"A"]
supported <- abs(a)>=strong & em$min_depth>=minimum & em$panel$tail
in_first <- which(supported & em$panel$gain12)
i <- in_first[1]
print(em$panel[i,1:7])
print(c(A=a[i],favored=ifelse(a[i]>0,"plus","minus")))
print(em$percent[i,c("ctrl_M1","mut_M1"),])

# 2. The last digit indexes the *selection* batch, so use the other
# batch for the genotype contrast. Neither coverage nor effect size
# gives an eligible CpG more than one vote within a screen.
sites <- list()
for (screen in screens) {
  index <- which(supported & em$panel[[paste0("gain",screen)]])
  batch <- 3L-as.integer(substr(screen,2,2))
  for (pair in paste0(c("M","F"),batch)) {
    ctrl <- em$percent[index,paste0("ctrl_",pair),]
    mut <- em$percent[index,paste0("mut_",pair),]
    plus <- a[index]>0
    sites[[paste(screen,pair)]] <- data.frame(screen,pair,panel_index=index-1L,
       chrom=em$panel$chrom[index],pos0=em$panel$pos0[index],A=a[index],
       ctrl_high=ifelse(plus,ctrl[,1],ctrl[,2]),ctrl_low=ifelse(plus,ctrl[,2],ctrl[,1]),
       mut_high=ifelse(plus,mut[,1],mut[,2]),mut_low=ifelse(plus,mut[,2],mut[,1]))
  }
}
oriented <- bind_rows(sites)
stopifnot(!anyNA(oriented),!anyDuplicated(oriented[c("pair","screen","panel_index")]))
sides <- oriented %>% group_by(screen,pair) %>%
  summarise(sites=n(),across(c(ctrl_high,ctrl_low,mut_high,mut_low),mean),
      high_change=mut_high-ctrl_high,low_change=mut_low-ctrl_low,
      gap_change=high_change-low_change,.groups="drop")
print(sides)
print(colMeans(sides[c("high_change","low_change","gap_change")]))
write_precise(oriented,file.path(out,"em_preferred_sites.tsv.gz"))
write_precise(sides,file.path(out,"em_preferred.tsv"))

# 3. Agreement in means need not imply agreement at individual sites.
# In this comparison common support covers EM and evoC together.
# Recompute the average of the two sexes at each site before correlating
# the two assays within a screen. Screens reuse the same pools and sites.
stopifnot(!anyDuplicated(joint[c("depth","screen","panel_index")]))
comparison <- joint %>% mutate(evoC_change=(evoC_F+evoC_M)/2,EM_change=(EM_F+EM_M)/2) %>%
  group_by(depth,screen) %>% summarise(sites=n(),r=cor(evoC_change,EM_change),
      evoC=mean(evoC_change),EM=mean(EM_change),.groups="drop")
print(comparison %>% group_by(depth) %>% summarise(across(c(r,evoC,EM),mean)))
write_precise(comparison,file.path(out,"strand_agreement.tsv"))

# 4. In an independent normal atlas, a discordant observation has
# one modified and one unmodified call at the same CpG in one nucleus.
# These two calls need not come from the same DNA molecule. Here
# both preference scores favor the same side, with |A| >= 1 and
# TET difference >= 0.5 SD in that direction. This differs from step 1.
example <- atlas[["one_pair 1 both"]]$values[["11 gain"]]
print(head(example[,c("n","high_only","low_only")]))
totals <- list()
for (half in 1:2) {
  selected <- atlas[[paste("one_pair",half,"both")]]$values
  for (name in names(selected)) {
    x <- selected[[name]]
    stopifnot(all(x[,"one"]==x[,"n"]),all(x[,"high_only"]+x[,"low_only"]<=x[,"n"]))
    totals[[paste(half,name)]] <- data.frame(half,screen=sub(" .*","",name),group=sub(".* ","",name),
            n=sum(x[,"n"]),high_only=sum(x[,"high_only"]),low_only=sum(x[,"low_only"]))
  }
}
halves <- bind_rows(totals)
frequencies <- halves %>% group_by(screen,group) %>%
   summarise(across(c(n,high_only,low_only),sum),discordant=high_only+low_only,
      favored_pct=100*high_only/discordant,.groups="drop")
print(frequencies)
write_precise(halves,file.path(out,"atlas_halves.tsv"))
write_precise(frequencies,file.path(out,"atlas_orientations.tsv"))
cat("Saved EM and joint depth comparisons and four atlas screens in",out,"\n")
