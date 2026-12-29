# 97_conference/section_97cf03_compartments.R
# Does a gene with an adult 5mCG gain more often have an A-compartment
# assignment? Unit: one symbol, assigned by the closest annotated HOMER bin.
# Inputs: adult diffcompartments.txt, 97cf01 symbol calls.
# Outputs: tables/compartment_bins.tsv.gz, compartment_genes.tsv.gz,
# missing_compartment.tsv.gz and compartment_tests.tsv.
# Working directory: research/R
# Rscript 97_conference/section_97cf03_compartments.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_conference/tables"
file <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),
    "mariner_hi-c/tads/tad-pc-analysis/inputs/late/diffPC/diffcompartments.txt")
raw <- read.delim(file,quote="",comment.char="",check.names=FALSE)
calls <- data.table::fread(file.path(out,"paired.tsv.gz"),data.table=FALSE)
pc <- grep("bedGraph avg over given bp",names(raw),value=TRUE)
stopifnot(length(pc)==6L)
print(pc)

# 1. Use the first three control tracks for this historical sign test.
# Assign zero to B. A separate shift is about the change in PC1 and
# does not set the A/B label.
difference <- grep("ctrl vs[.] mut Difference",names(raw),ignore.case=TRUE)[1]
adjusted <- grep("ctrl vs[.] mut adj[.] p-value",names(raw),ignore.case=TRUE)[1]
bins <- data.frame(bin_row=seq_len(nrow(raw)),gene=raw[["Gene Name"]],chr=raw$Chr,
       start=raw$Start,end=raw$End,dist_to_tss=raw[["Distance to TSS"]],
       mean_ctrl_pc1=rowMeans(raw[pc[1:3]],na.rm=TRUE),
       difference=raw[[difference]],adj_pvalue=raw[[adjusted]]) %>%
    mutate(compartment=if_else(mean_ctrl_pc1>0,"A","B"),
           shift=case_when(adj_pvalue<.05 & difference>.30~"B to A",
                           adj_pvalue<.05 & difference< -.30~"A to B",TRUE~"Stable"))
print(count(bins,compartment,shift))

# 2. Several annotated bins can point to one gene. The closest absolute
# distance wins. Retain the source order when there are ties.
ranked <- bins %>% filter(!is.na(gene),gene!="") %>% group_by(gene) %>%
    mutate(rank=row_number(abs(dist_to_tss)), tied_min=sum(abs(dist_to_tss)==min(abs(dist_to_tss)))) %>% ungroup()
nearest <- filter(ranked,rank==1L)
print(filter(ranked,gene=="Syt1") %>% arrange(rank) %>% head())
unmatched <- bind_rows(
    anti_join(select(calls,gene),nearest,by="gene") %>% mutate(missing="bin"),
    anti_join(select(nearest,gene),calls,by="gene") %>% mutate(missing="DNA"))
print(count(unmatched,missing))
joint <- nearest %>% inner_join(select(calls,gene,pass_M,pass_H,points_M,points_H),
                                by="gene",relationship="one-to-one")
stopifnot(!anyDuplicated(joint$gene),!anyNA(joint$compartment))
write_precise(ranked,file.path(out,"compartment_bins.tsv.gz"))
write_precise(unmatched,file.path(out,"missing_compartment.tsv.gz"))
write_precise(joint,file.path(out,"compartment_genes.tsv.gz"))

# 3. Each category is compared with every other measured gene, including
# genes not called for that chemical form. There is one conditional odds
# ratio per table. These four historical tests have no family adjustment.
enrichment <- function(positive, target, description) {
    in_target <- joint$compartment==target
    a <- sum(positive & in_target)
    b <- sum(positive & !in_target)
    c <- sum(!positive & in_target)
    d <- sum(!positive & !in_target)
    contingency <- matrix(c(a,b,c,d),nrow=2,byrow=TRUE)
    test <- fisher.test(contingency)
    data.frame(test=description,positive_set_n=sum(positive),expected_compartment=target,
       a,b,c,d,odds_ratio=unname(test$estimate),ci_lower=test$conf.int[1],ci_upper=test$conf.int[2],
       p_value=test$p.value,pct_in_expected=100*a/(a+c),pct_in_other=100*b/(b+d))
}
higher <- enrichment(joint$pass_M & joint$points_M>0,"A","mC hyper -> A enriched")
print(higher)
tests <- bind_rows(higher,
    enrichment(joint$pass_M & joint$points_M<0,"B","mC hypo -> B enriched"),
    enrichment(joint$pass_H & joint$points_H<0,"A","hmC hypo -> A enriched"),
    enrichment(joint$pass_H & joint$points_H>0,"B","hmC hyper -> B enriched"))
print(tests)
write_precise(tests,file.path(out,"compartment_tests.tsv"))
cat("Saved the four compartment comparisons in",out,"\n")
