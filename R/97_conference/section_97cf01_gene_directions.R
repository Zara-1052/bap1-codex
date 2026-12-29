# 97_conference/section_97cf01_gene_directions.R
# How many markers passed the adult DNA cutoff, and how many symbols
# changed in both forms? Conference pages 7 and 8 use minimum-q gene
# representatives, including non-autosomal rows.
# Unit: one gene symbol and one chemical form.
# Inputs: 06e adult run-5 calls and 65p04 chromatin classes.
# Outputs: tables/directions.tsv, classifications.tsv.gz, paired.tsv.gz,
# quadrant_counts.tsv, state_totals.tsv, state_members.tsv.gz and distributions.rds.
# Working directory: research/R
# Rscript 97_conference/section_97cf01_gene_directions.R

suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
})
source("shared/precision.R")
out <- "97_conference/tables"
dir.create(out, recursive=TRUE,showWarnings=FALSE)
calls <- readRDS("06_reported_regions/historical/annotations/gene_calls.rds")
annotations <- readRDS("65_methylation_panels/tables/dmr_states.rds")
alpha <- .05
focus <- c("Syt1","Zbtb20","Trpm3","Epha3","Mcu","Cntnap2","Lpp","Dlgap1","Arhgap26","Cdh8")

# 1. A fold change and a difference of percentages answer different
# questions. Use fractions for the paired scatter and points for the
# historical distributions. An underflowed q is shown at height 300.
m <- calls$adult_mc
h <- calls$adult_hmc
stopifnot(!anyDuplicated(m$gene), !anyDuplicated(h$gene))
classify <- function(x,mark) {
    x %>% transmute(mark, gene, chr, start, end, difference=mod_difference,
        points=100*mod_difference, q=dmr_qvalue, pass=q<alpha,
        height=-log10(pmax(q,1e-300)),
        direction=case_when(!pass~"below",points>0~"higher",TRUE~"lower"),
        label=if_else(pass & gene %in% focus,gene,NA_character_))
}
methyl <- classify(m, "5mCG")
hydroxy <- classify(h, "5hmCG")
print(filter(methyl,gene=="Syt1"))
classes <- bind_rows(methyl,hydroxy)
summary <- classes %>% group_by(mark) %>% summarise(tested=n(), significant=sum(pass),
    increased=sum(direction=="higher"),decreased=sum(direction=="lower"),
    mean_significant=mean(points[pass]),mean_increase=mean(points[direction=="higher"]),
    mean_decrease=mean(points[direction=="lower"]),.groups="drop")
print(as.data.frame(summary))
write_precise(summary,file.path(out,"directions.tsv"))
write_precise(classes,file.path(out,"classifications.tsv.gz"))

# 2. Use the conference sign convention. Q1 is lower on both axes and
# Q3 is higher on both. Keep loci from both independent symbol selections.
paired <- methyl %>% inner_join(hydroxy, by="gene",suffix=c("_M","_H"),relationship="one-to-one") %>%
    mutate(same_interval = chr_M==chr_H & start_M==start_H & end_M==end_H,
           both = pass_M & pass_H, combined=abs(difference_M)+abs(difference_H),
           quadrant=case_when(!both ~ "outside", difference_M<0 & difference_H<0 ~ "Q1",
               difference_M<0 & difference_H>0 ~ "Q2",difference_M>0 & difference_H>0 ~ "Q3",
               difference_M>0 & difference_H<0 ~ "Q4",TRUE~"zero"))
stopifnot(nrow(paired)==nrow(m), nrow(paired)==nrow(h))
print(count(paired,same_interval,both))
selected <- filter(paired,both)
quadrants <- selected %>% count(quadrant) %>% mutate(pct=100*n/sum(n),
    x=if_else(quadrant %in% c("Q1","Q2"),-1,1)*max(abs(selected$difference_M))*.55,
    y=if_else(quadrant %in% c("Q1","Q4"),-1,1)*max(abs(selected$difference_H))*.55)
print(quadrants)
write_precise(paired,file.path(out,"paired.tsv.gz"))
write_precise(quadrants,file.path(out,"quadrant_counts.tsv"))

# 3. The original 5hmCG bars could inherit a state only from a significant
# 5mCG row. Preserve that subset. Apply each mark's own region assignment
# separately to show how the denominator changes.
m_state <- annotations$gene_mc %>% select(gene,mc_state=chromatin_state)
h_state <- annotations$gene_hmc %>% select(gene,hmc_state=chromatin_state)
members <- paired %>% select(gene,pass_M,pass_H,points_M,points_H,same_interval) %>%
    left_join(m_state, by="gene",relationship="one-to-one") %>%
    left_join(h_state, by="gene",relationship="one-to-one") %>%
    mutate(historical_H=pass_M & pass_H, own_H=pass_H)
stopifnot(!anyNA(members))
print(head(filter(members,own_H & !historical_H)))
state_counts <- function(state,change,keep,definition) {
    data.frame(state=state[keep],rise=change[keep]>0) %>% group_by(state) %>%
        summarise(definition,measured=n(),increased=sum(rise),decreased=sum(!rise),
                  pct=100*increased/measured,.groups="drop")
}
states <- with(members,bind_rows(state_counts(mc_state,points_M,pass_M,"5mCG"),
        state_counts(mc_state,points_H,historical_H,"5hmCG using 5mCG list"),
        state_counts(hmc_state,points_H,own_H,"5hmCG own list")))
print(states)
write_precise(members,file.path(out,"state_members.tsv.gz"))
write_precise(states,file.path(out,"state_totals.tsv"))

# 4. Preserve the actual histogram bins and violin densities. The
# histograms include all tests, the violins only the significant rows.
histogram <- function(x) {
    p <- ggplot(x,aes(points,fill=pass)) + geom_histogram(bins=50)
    ggplot_build(p)$data[[1]]
}
histograms <- list(M=histogram(methyl),H=histogram(hydroxy))
violin <- filter(classes,pass)
shapes <- ggplot_build(ggplot(violin,aes(mark,points)) +
    geom_violin(quantiles=c(.25,.5,.75),quantile.linetype=1))$data[[1]]
saveRDS(list(histograms=histograms,violin=shapes),file.path(out,"distributions.rds"))
cat("Saved the symbol-level comparisons and distribution data in",out,"\n")
