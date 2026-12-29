# 97_explanations/section_97ex09_two_parts_of_a_gene.R
# Does 5hmCG move in opposite directions inside and outside a gain peak?
# Unit    A nonoverlapping coding gene with two disjoint sets of CpGs.
# Inputs  38a genes and sites, 38k1 means and matched site support,
#         97ex08 gene list. Positions must be shared across all 16 pools.
# Outputs 97_explanations/tables/same_gene_{membership.tsv.gz,example.tsv.gz,
#         effects.tsv,changes.tsv.gz,groups.tsv}.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex09_two_parts_of_a_gene.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_explanations/tables"
table_dir <- "38_gene_contacts/tables"
genes <- as.data.frame(readRDS(file.path(table_dir,"genes.rds")))
arms <- as.data.frame(readRDS(file.path(table_dir,"paired_genes.rds")))
bodies <- read.delim(file.path(out,"amount_eligibility.tsv.gz"))
minimum <- 10L
example <- "Kirrel3"

# 1. Every control and mutant percentage here is an average across
# eligible CpGs in one part of a gene. A CpG is inside if it lies in
# any full gain peak. Keep the outside CpGs even in a loss peak.
# A gene with no sites in one part cannot supply its own comparison.
support <- bind_rows(lapply(paste0("chr",1:19),function(chr) {
  z <- readRDS(file.path(table_dir,"gene_arms",paste0(chr,".rds")))
  data.frame(chrom=chr,as.data.frame(z$support$all)[c("gene","inside","rest")])
}))
body_ids <- filter(bodies,unit=="genes",selected)$row_id
candidates <- genes %>% transmute(gene=row_id,gene_id,name,chrom,start,end,eligible,clean_v2,isolated,keep,
                                   long_body=row_id %in% body_ids)
membership <- candidates %>% left_join(support,by=c("gene","chrom"),relationship="one-to-one") %>%
   mutate(inside=coalesce(inside,0L),rest=coalesce(rest,0L),
          paired=keep & inside>=minimum & rest>=minimum)
print(with(membership,table(long_body,paired)))
print(head(filter(membership,keep,!paired)))
write_precise(membership,file.path(out,"same_gene_membership.tsv.gz"))

# 2. Compare the four actual changes at one gene. At each CpG use the
# corresponding adult mutant and control pool. Modifications at
# neighboring positions need not move together.
chosen_gene <- filter(membership,name==example)
stopifnot(nrow(chosen_gene)==1L,chosen_gene$paired)
loci <- as.data.frame(readRDS(file.path(table_dir,"genic",paste0(chosen_gene$chrom,".rds"))))
trace <- loci[loci$gene==chosen_gene$gene,c("gene","pos","dist","Up","active",paste0("H",8:15))]
for (i in 8:11)
  trace[[paste0("change_",i)]] <- trace[[paste0("H",i+4L)]]-trace[[paste0("H",i)]]
print(trace %>% group_by(Up) %>% summarise(n=n(),across(starts_with("change_"),mean)))
write_precise(trace,file.path(out,"same_gene_example.tsv.gz"))

# 3. Match by row ID and fold before subtraction. The full-sample
# comparison includes every gene with support in both arms. A zero
# typed denominator makes the corresponding share undefined only.
inside <- subset(arms,arm=="inside")
outside <- subset(arms,arm=="rest")
key <- c("chrom","test","fold","gene")
stopifnot(!anyDuplicated(inside[key]),!anyDuplicated(outside[key]),
          !nrow(anti_join(inside,outside,by=key)),!nrow(anti_join(outside,inside,by=key)))
values <- c("M","H","T","F","control_T","control_H","den")
pairs <- inner_join(inside[c(key,values)],outside[c(key,values)],by=key,
                    relationship="one-to-one",suffix=c("_in","_out")) %>%
   left_join(membership[c("chrom","gene","gene_id","name","long_body")],
             by=c("chrom","gene"),relationship="many-to-one") %>%
   mutate(defined=is.finite(F_in) & is.finite(F_out),gap_M=M_in-M_out,gap_H=H_in-H_out,gap_T=T_in-T_out,
          gap_control_T=control_T_in-control_T_out,gap_control_H=control_H_in-control_H_out)
primary <- filter(pairs,test=="all")
stopifnot(!anyNA(pairs$gene_id),setequal(primary$gene,membership$gene[membership$paired]),
          min(pairs$den_in,pairs$den_out)>=minimum)
print(filter(primary,name==example))
write_precise(pairs,file.path(out,"same_gene_changes.tsv.gz"))

# 4. The original ATAC checks restrict each arm to sites inside or
# outside accessible peaks. They have no control-DNA balancing bins.
# THearly instead balances adult T and H and early T within a gene.
# It uses the other DNA batch for testing. There is no combined match.
groups <- pairs %>% group_by(test,fold) %>% summarise(
   n=n(),typed=sum(defined),long_body=sum(long_body),
   opposing=sum(H_in>0 & H_out<0),reverse=sum(H_in<0 & H_out>0),
   .groups="drop")
effects <- pairs %>% group_by(test,fold) %>% summarise(n=n(),
     across(c(M_in,M_out,H_in,H_out,T_in,T_out,gap_M,gap_H,gap_T,gap_control_T,gap_control_H),mean),
     .groups="drop")
print(as.data.frame(effects %>% filter(test %in% c("all","THearly","outside_ATAC","ATAC","unmatched"))))
write_precise(groups,file.path(out,"same_gene_groups.tsv"))
write_precise(effects,file.path(out,"same_gene_effects.tsv"))
cat("Saved separate access restrictions and chemistry matches in",out,"\n")
