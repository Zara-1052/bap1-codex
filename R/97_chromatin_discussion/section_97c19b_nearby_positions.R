# 97_chromatin_discussion/section_97c19b_nearby_positions.R
# How much of an age difference reflects position within a region?
# Unit    Opposite flanks of one summit or two internal positions in a single gene.
# Inputs  29s06 side ratios and 29s25 contributions, 29c23 contributions from 25 kb gene interiors.
# Outputs 97_chromatin_discussion/tables/{flank_effects,locality,age_components}.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c19b_nearby_positions.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

sides <- "29_sides/tables"
gene_dir <- "29_coding/tables"
bands <- c("inner","near","outer")

# 1. The site with more H3K36me2 response can be on either side
# of the central 1 kb tile. Selecting in the inner band and then
# measuring in the outer band provides a check on localization.
# The three regions are tile offsets 1–2, 3–10 and 11–50.
flanks <- function(kind,definition) {
  measured <- read.delim(file.path(sides,paste0("side_",kind,"_samples.tsv.gz")))
  measured %>% filter(mode==definition,driver=="k36me2",model=="local",frac==.25,
       where %in% bands,scope=="complete" | (scope=="within_gene" & region==where)) %>%
     transmute(scope,mode,region,where,stage,sample,condition,rep,ratio=log2(upper/lower))
}
values <- bind_rows(flanks("plot","plot"),flanks("raw","map30"))
print(filter(values,stage=="adult",mode=="plot",region=="inner",where=="inner",scope=="complete"))
pairs <- values %>% select(-sample) %>%
   tidyr::pivot_wider(names_from=condition,values_from=ratio) %>% mutate(effect=mut-ctrl)
stopifnot(!anyNA(pairs))
effects <- pairs %>% group_by(mode,scope,stage,region,where) %>%
   summarise(pairs=n(),delta=mean(effect),half=qt(.975,pairs-1)*sd(effect)/sqrt(pairs),
      low=delta-half,high=delta+half,.groups="drop") %>% select(-half)
print(filter(effects,stage=="adult",region==where))
write_precise(effects,file.path(out,"flank_effects.tsv"))
comparison <- effects %>% filter(stage=="adult",scope=="complete") %>%
  group_by(mode,region) %>% summarise(same=delta[where==region],other_min=min(delta[where!=region]),
    most_negative=same<other_min,.groups="drop")
print(comparison)
write_precise(comparison,file.path(out,"locality.tsv"))

# 2. A locus gaining more total fragments can change the pooled
# ratio even if its two sides retain the same proportions. 29s25
# separates that contribution using per-locus shares and amounts.
# Each crossed sample combination uses the partner's share for
# a locus with zero signal. 29c23 does the corresponding calculation
# within expressed genes with at least two 25 kb interior blocks.
flank_terms <- read.delim(file.path(sides,"side_contribution_loci.tsv.gz")) %>%
  filter(scope=="complete",region==where) %>%
  transmute(population="summit flanks",id,region,age,contribution_within,contribution_amount)
gene_terms <- read.delim(file.path(gene_dir,"within_contribution_initial_genes.tsv.gz")) %>%
  filter(mode=="map30",driver=="k36",area=="internal",match=="sequence",baseline=="none",
         subset=="all",zero=="carry") %>%
  transmute(population="gene interiors",id,region="25kb",age=outcome,
       contribution_within,contribution_amount)
terms <- bind_rows(flank_terms,gene_terms)
stopifnot(!anyDuplicated(terms[c("population","id","region","age")]))
print(head(terms))
ages <- terms %>% group_by(population,region,age) %>%
   summarise(contributing=n(),within=sum(contribution_within),amount=sum(contribution_amount),
       total=within+amount,.groups="drop")

# 3. Subtract the P12 term from the adult term under each grouping.
# These are relative mapped-fragment measurements. Neither grouping
# breaks the earlier ratio between distinct central sites into parts.
difference <- ages %>% group_by(population,region) %>%
   summarise(age_label="adult_minus_early",contributing=first(contributing),
     across(c(within,amount,total),~.x[age=="adult"]-.x[age=="early"]),.groups="drop") %>%
   rename(age=age_label)
components <- bind_rows(ages,difference)
print(as.data.frame(components))
write_precise(components,file.path(out,"age_components.tsv"))
cat("Saved crossed-band measurements and within-locus contributions in",out,"\n")
