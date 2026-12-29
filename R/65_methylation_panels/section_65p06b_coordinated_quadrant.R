# 65_methylation_panels/section_65p06b_coordinated_quadrant.R
# Does the 5mC-up, 5hmC-down quadrant predominate beyond co-significant intervals?
# Unit    A gene interval or one pair of minimum-q symbol representatives.
# Inputs  65p01 interval calls, 65p04 minimum-q gene calls and raw run-5 BEDs.
# Outputs 65_methylation_panels/tables/ gene_quadrants.tsv, quadrant_members.rds
#         and the independent row-by-row check in quadrant_representations.tsv.
# From research/R run
# Rscript 65_methylation_panels/section_65p06b_coordinated_quadrant.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
loci <- read_panel_file("cg_coordination_interval_calls.tsv.gz")
calls <- read_panel_file("dmr_states.rds")
labels <- c("Q4 mC up/hmC down","Q2 mC down/hmC up","Q1 both up","Q3 both down","on an axis")

# 1. Count an exact zero separately. The expectation uses the two
# marginal sign frequencies in the same population as the observed rate.
quadrant <- function(m,h) {
  case_when(m>0 & h<0 ~ labels[1],m<0 & h>0 ~ labels[2],m>0 & h>0 ~ labels[3],
            m<0 & h<0 ~ labels[4],TRUE ~ labels[5])
}
loci <- loci %>% mutate(m=100*mc_diff,h=100*hmc_diff,mc=mc_q<alpha,hmc=hmc_q<alpha,
                         quadrant=quadrant(m,h))
both <- filter(loci,mc & hmc)
print(table(both$quadrant))
cat("Observed Q4 percentage",100*mean(both$quadrant==labels[1]),
    "and expectation",100*mean(both$m>0)*mean(both$h<0),"\n")

describe_quadrants <- function(d,label) {
  n <- nrow(d)
  out <- data.frame(population=label,n,rho_spearman=cor(d$m,d$h,method="spearman"),
    pct_mC_up=100*mean(d$m>0),pct_hmC_down=100*mean(d$h<0),
    pct_Q4_expected_if_signs_independent=100*mean(d$m>0)*mean(d$h<0))
  for (q in labels) {
    hits <- sum(d$quadrant==q)
    out[[paste0("n_",q)]] <- hits
    out[[paste0("pct_",q)]] <- 100*hits/n
  }
  out
}

# 2. The historical symbol comparison does not require shared coordinates.
# It can count a paired call even if it does not refer to the same locus.
m <- calls$gene_mc %>% filter(significant) %>% transmute(gene,m=100*mod_difference)
h <- calls$gene_hmc %>% filter(significant) %>% transmute(gene,h=100*mod_difference)
by_gene <- inner_join(m,h,by="gene",relationship="one-to-one") %>%
  mutate(quadrant=quadrant(m,h))
summary <- bind_rows(describe_quadrants(both,"co-significant (05, interval-paired)"),
  describe_quadrants(loci,"all tested intervals"),
  describe_quadrants(filter(loci,!mc & !hmc),"neither significant"),
  describe_quadrants(filter(loci,xor(mc,hmc)),"exactly one significant"),
  describe_quadrants(by_gene,"co-significant (05 lab: symbol join, independent q dedup)"))
print(summary)
write_precise(summary,file.path(panel_dir,"gene_quadrants.tsv"))

# 3. Check the alternative pairing in the independent review. It
# compared ordered BED keys before taking differences in the same row.
# Reuse the original decimal decoder to expose any changes to rank ties.
pd <- reticulate::import("pandas",convert=FALSE)
decode <- function(mark) {
  d <- reticulate::py_to_r(pd$read_csv(bed_file("genes",mark),sep="\t"))
  d %>% transmute(chrom=paste0("chr",Chromosome),start=Start,end=End,gene=Name,
                  diff=mod_difference,q=dmr_qvalue,sig=q<alpha)
}
raw_mc <- decode("mc")
raw_hmc <- decode("hmc")
key <- c("chrom","start","end","gene")
stopifnot(all(raw_mc[key]==raw_hmc[key]),all(loci[key]==raw_mc[key]))
direct <- data.frame(m=100*raw_mc$diff,h=100*raw_hmc$diff,mc=raw_mc$sig,hmc=raw_hmc$sig)
direct$quadrant <- quadrant(direct$m,direct$h)
handed <- reticulate::py_to_r(pd$read_csv(reticulate::import("io",convert=FALSE)$StringIO(
  paste(c("mc\thmc",sprintf("%.15g\t%.15g",loci$mc_diff,loci$hmc_diff)),collapse="\n")),sep="\t"))
transferred <- transform(loci,m=100*handed$mc,h=100*handed$hmc)
transferred$quadrant <- quadrant(transferred$m,transferred$h)
sensitivity <- bind_rows(lapply(c("raw","handoff","full"),function(source) {
  d <- switch(source,raw=direct,handoff=transferred,full=loci)
  changed <- loci$quadrant!=d$quadrant
  selected <- d$mc & d$hmc
  data.frame(source,changed_quadrants=sum(changed),selection_changes=sum(selected!=(loci$mc & loci$hmc)),
    ranks_mc=sum(rank(d$m)!=rank(loci$m)),ranks_hmc=sum(rank(d$h)!=rank(loci$h)),
    rho_all=cor(d$m,d$h,method="spearman"),rho_both=cor(d$m[selected],d$h[selected],method="spearman"))
}))
print(sensitivity,digits=16)
write_precise(sensitivity,file.path(panel_dir,"quadrant_representations.tsv"))
saveRDS(list(ordered_mc=raw_mc,ordered_hmc=raw_hmc,by_gene=by_gene,
             interval=loci[c(key,"mc","hmc","quadrant")],transferred=transferred[c("m","h")]),
        file.path(panel_dir,"quadrant_members.rds"))
cat("Saved four interval populations and the earlier symbol join in",panel_dir,"\n")
