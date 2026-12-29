# 65_methylation_panels/section_65p10_polycomb_gene_definitions.R
# Which gene-body definition of Polycomb entered the laboratory comparisons?
# Unit    One symbol eligible for the historical 5hmCG-share calculation.
# Inputs  66t3 eligible genes, 65p04 overlap flags and 65p01 unique symbols.
# Outputs 65_methylation_panels/tables/ polycomb_gene_classification.tsv.gz,
#         polycomb_{fisher_tests,methylation_magnitude,per_chromatin_state_enrichment}.tsv
#         and the same tests among unambiguous symbols.
# From research/R run
# Rscript 65_methylation_panels/section_65p10_polycomb_gene_definitions.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_panels/panel_inputs.R")
symbols <- as.data.frame(readRDS(file.path(assay_tables,"legacy86/gene_marks.rds"))$genes)
gene_calls <- read_panel_file("dmr_states.rds")$gene_mc
unique_loci <- read_panel_file("cg_coordination_unique_symbols.tsv.gz")
roles <- c("Chromatin State","Strict (no Bivalent)","H3K27me3 overlap")
categories <- c(state_order[1:6],"Other")
outcomes <- c("mC hyper","mC hypo","hmC hyper","hmC hypo")

# 1. The earlier share calculation required a finite difference of
# 5hmCG shares and total typed modification at least 1% in one group.
# This already excludes some otherwise measured gene bodies. "Other"
# in this version corresponds to "Unmarked" in the later tables.
key <- c("gene","chr","start","end")
flags <- gene_calls %>% select(all_of(key),H3K27me3,chromatin_state)
paired <- inner_join(symbols,flags,by=key,suffix=c("",".overlap"),relationship="one-to-one")
stopifnot(nrow(paired)==nrow(symbols),identical(paired$chromatin_state,paired$chromatin_state.overlap))
genes <- paired %>% transmute(gene,chr,start,end,
    chromatin_state=if_else(chromatin_state=="Unmarked","Other",chromatin_state),
    is_polycomb_broad=chromatin_state %in% polycomb,
    is_polycomb_strict=chromatin_state %in% polycomb[1:2],
    h3k27me3_overlap=H3K27me3,mc_diff,mc_sig,mc_hyper=mc_sig & mc_diff>0,mc_hypo=mc_sig & mc_diff<0,
    hmc_diff,hmc_sig,hmc_hyper=hmc_sig & hmc_diff>0,hmc_hypo=hmc_sig & hmc_diff<0,dmr_status)
print(with(genes,table(is_polycomb_broad,h3k27me3_overlap)))
write_precise(genes,file.path(panel_dir,"polycomb_gene_classification.tsv.gz"))

# 2. The broad set includes bivalent promoters. The strict set omits
# them. A simple H3K27me3 overlap ignores competing mark labels.
# Keep the 12 core tests and seven per-state tests in the same BH family.
compare_calls <- function(flag,call,label) {
  a <- sum(flag & call)
  b <- sum(!flag & call)
  c <- sum(flag & !call)
  d <- sum(!flag & !call)
  tab <- matrix(c(a,b,c,d),nrow=2L,byrow=TRUE)
  test <- fisher.test(tab)
  data.frame(test=label,n_universe=sum(tab),n_polycomb=a+c,n_dmr=a+b,a,b,c,d,
    odds_ratio=unname(test$estimate),ci_lower=test$conf.int[1],ci_upper=test$conf.int[2],
    p_value=test$p.value,pct_polycomb_dmr=100*a/(a+c),pct_non_polycomb_dmr=100*b/(b+d))
}
print(compare_calls(genes$is_polycomb_broad,genes$mc_hyper,"Chromatin State × mC hyper"))
all_tests <- function(d) {
  flags <- setNames(d[c("is_polycomb_broad","is_polycomb_strict","h3k27me3_overlap")],roles)
  calls <- setNames(d[c("mc_hyper","mc_hypo","hmc_hyper","hmc_hypo")],outcomes)
  core <- lapply(names(flags),function(f) bind_rows(lapply(names(calls),function(x) {
    compare_calls(flags[[f]],calls[[x]],paste(f,"×",x))
  })))
  by_state <- lapply(categories,function(s) compare_calls(d$chromatin_state==s,d$mc_hyper,
                                                           paste0("State:",s," × mC hyper")))
  bind_rows(core,by_state) %>% mutate(q_value=p.adjust(p_value,"BH"))
}
tests <- all_tests(genes)
print(tests)
write_precise(tests,file.path(panel_dir,"polycomb_fisher_tests.tsv"))
state_stats <- tests %>% filter(startsWith(test,"State:")) %>%
  transmute(chromatin_state=categories,or_state=odds_ratio,p_state=p_value,q_state=q_value)
state <- genes %>% group_by(chromatin_state) %>%
  summarise(n_total=n(),n_mc_hyper=sum(mc_hyper),n_mc_hypo=sum(mc_hypo),n_mc_sig=sum(mc_sig),
      pct_hyper=100*mean(mc_hyper),pct_hypo=100*mean(mc_hypo),pct_sig=100*mean(mc_sig),.groups="drop") %>%
  left_join(state_stats,by="chromatin_state",relationship="one-to-one") %>%
  mutate(sig_label=case_when(q_state<.001 ~ "***",q_state<.01 ~ "**",q_state<alpha ~ "*",TRUE ~ "ns"))
write_precise(state,file.path(panel_dir,"polycomb_per_chromatin_state_enrichment.tsv"))

# 3. Magnitude among significant genes is a separate comparison. Use
# the broad flag and the original fraction scale, with a four-test BH family.
magnitudes <- function(d) {
  results <- list()
  for (mark in marks) for (direction in c("hyper","hypo")) {
    selected <- d[[paste(mark,direction,sep="_")]]
    value <- abs(d[[paste0(mark,"_diff")]])
    a <- value[selected & d$is_polycomb_broad]
    b <- value[selected & !d$is_polycomb_broad]
    stopifnot(min(length(a),length(b))>=3)
    fit <- wilcox.test(a,b)
    results[[paste(mark,direction)]] <- data.frame(mark=toupper(mark),direction,polycomb_n=length(a),
      polycomb_median=median(a),polycomb_mean=mean(a),non_polycomb_n=length(b),non_polycomb_median=median(b),
      non_polycomb_mean=mean(b),wilcox_p=fit$p.value,wilcox_stat=unname(fit$statistic))
  }
  bind_rows(results) %>% mutate(wilcox_q=p.adjust(wilcox_p,"BH"))
}
amount <- magnitudes(genes)
print(amount)
write_precise(amount,file.path(panel_dir,"polycomb_methylation_magnitude.tsv"))

# 4. As in 65p03, remove ambiguous symbols if the two marks must
# describe one locus. Recompute each family within its new universe.
single <- filter(genes,gene %in% unique_loci$gene)
write_precise(filter(genes,!gene %in% single$gene),file.path(panel_dir,"polycomb_ambiguous.tsv"))
single_tests <- all_tests(single)
single_amount <- magnitudes(single)
print(table(historical=tests$q_value<alpha,unique=single_tests$q_value<alpha))
write_precise(single_tests,file.path(panel_dir,"polycomb_fisher_unique.tsv"))
write_precise(single_amount,file.path(panel_dir,"polycomb_magnitude_unique.tsv"))
cat("Saved",nrow(genes),"eligible symbols and",nrow(single),"unambiguous symbols in",panel_dir,"\n")
