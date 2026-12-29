# 65_gst_exposure/section_65ge03_nearest_ties.R
# Does choosing the first GST peak at a tied TSS favor a significant gain?
# Unit    One unambiguous adult DNA gene symbol with an assigned GST peak
#         and a knownGene H2AK119ub measurement.
# Inputs  Run-5 mC and hmC gene tests, 66q1 full GST assignments, 66t1 and 70h.
# Outputs 65_gst_exposure/tables/{joint_symbols.rds,ambiguous_DNA.tsv,
#         joint_selection.tsv.gz,nearest_ties.tsv.gz,gene_opportunities.tsv,tie_switches.tsv}.
# From research/R run
# Rscript 65_gst_exposure/section_65ge03_nearest_ties.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_exposure/local_inputs.R")
mc_rows <- read_gene_tests("mc")
hmc_rows <- read_gene_tests("hmc")
peaks <- gst_input()
kr <- read_gst("gene_ub.tsv.gz",file.path(assay_tables,"legacy86"))
go <- read.delim("70_purkinje/tables/neuronal_mappings.tsv.gz")
example <- "Patj"

# 1. Match the two DNA effects on the complete locus and observed
# CpG count. For the remaining assays, a name-only join is safe only
# after separately removing all copies of any repeated DNA symbol.
dna_key <- c(region_key,"num_contexts")
mc <- mc_rows %>% distinct() %>%
   transmute(gene,chrom=chr,start,end,num_contexts,mc_diff=mod_difference,mc_q=dmr_qvalue)
hm <- hmc_rows %>% distinct() %>%
   transmute(gene,chrom=chr,start,end,num_contexts,hmc_diff=mod_difference,hmc_q=dmr_qvalue)
unpaired <- bind_rows(anti_join(mc,hm,by=dna_key),anti_join(hm,mc,by=dna_key))
if (nrow(unpaired)) {print(head(unpaired));stop("Incomplete coordinate pair")}
dna <- inner_join(mc,hm,by=dna_key,relationship="one-to-one") %>%
   mutate(cg_coordination=mc_diff>0 & hmc_diff<0 & mc_q<threshold & hmc_q<threshold,
          duplicated_name=duplicated(gene) | duplicated(gene,fromLast=TRUE))
print(table(dna$duplicated_name,dna$cg_coordination))
write_precise(filter(dna,duplicated_name),file.path(local_tables,"ambiguous_DNA.tsv"))
single <- filter(dna,!duplicated_name)

# 2. Retain all assignments at minimum absolute distance. The input
# table is in ascending FDR order. A positional tie-break can select
# another peak even when the distance is identical.
named <- peaks %>% filter(!is.na(SYMBOL),nzchar(SYMBOL)) %>%
   mutate(gain=FDR<threshold & Fold>0,dist=abs(distanceToTSS))
called <- filter(named,FDR<threshold)
stopifnot(!is.unsorted(named$FDR),!anyDuplicated(named[key]),
          all(named$end-named$start+1L==named$width),
          all((called$Conc_mut-called$Conc_ctrl)*called$Fold>0))
tied <- named %>% group_by(SYMBOL) %>%
   filter(dist==min(dist)) %>% mutate(first=row_number()==1L,
      n_tied=n(),gain_ambiguous=n_distinct(gain)>1L) %>% ungroup() %>%
   arrange(seqnames,start,end) %>% mutate(by_position=!duplicated(SYMBOL))
print(tied %>% filter(SYMBOL==example) %>% select(SYMBOL,input_row,start,Fold,FDR,dist,first,by_position))
write_precise(tied %>% select(SYMBOL,seqnames,start,end,input_row,Fold,FDR,gain,dist,
        geneId,geneStart,geneEnd,geneStrand,n_tied,gain_ambiguous,first,by_position),
       file.path(local_tables,"nearest_ties.tsv.gz"))
first <- tied %>% filter(first) %>% transmute(gene=SYMBOL,GST_nearest_gain=gain,first_peak=input_row)
position <- tied %>% filter(by_position) %>% transmute(gene=SYMBOL,GST_by_position=gain,
    within_dist_1kb=dist<=1000L,n_tied,gain_ambiguous,geneId,GST_peak_chr=seqnames,
    GST_peak_start=start,GST_peak_end=end,gst_gene_start=geneStart,gst_gene_end=geneEnd,
    gst_gene_tss=ifelse(geneStrand==1L,geneStart,geneEnd),position_peak=input_row)
stopifnot(all(named$geneStrand %in% 1:2))
all_assigned <- named %>% group_by(gene=SYMBOL) %>%
   summarise(GST_any_gain=any(gain),n=n(),gst_genes=n_distinct(geneId),gst_chroms=n_distinct(seqnames),
             .groups="drop") %>%
   inner_join(first,by="gene",relationship="one-to-one") %>%
   inner_join(position,by="gene",relationship="one-to-one")

# 3. An assigned transcript can lie outside the DNA interval. Test
# coordinates and Entrez agreement independently of either sign.
# The original gene end is still the reported BED end here.
ub <- kr %>% transmute(gene=symbol,kr_chr=chr,kr_start=start,kr_end=end,kr_entrez_id=entrez_id)
selection <- single %>% transmute(gene,chrom,start,end,assigned=gene %in% all_assigned$gene,
                  known_gene=gene %in% ub$gene)
print(with(selection,table(assigned,known_gene)))
write_precise(selection,file.path(local_tables,"joint_selection.tsv.gz"))
joint <- single %>%
   inner_join(all_assigned,by="gene",relationship="one-to-one") %>%
   inner_join(ub,by="gene",relationship="one-to-one") %>%
   mutate(is_neuronal=gene %in% go$symbol,
       kr_aligned=chrom==kr_chr & start<kr_end & end>=kr_start,
       gst_gene_aligned=chrom==GST_peak_chr & start<gst_gene_end & end>=gst_gene_start,
       id_agrees=geneId==kr_entrez_id & gst_genes==1L & gst_chroms==1L,
       aligned=kr_aligned & gst_gene_aligned & id_agrees,
       gst_overlaps_dna=chrom==GST_peak_chr & start<GST_peak_end & end>=GST_peak_start,
       width_bp=end-start)
stopifnot(!anyNA(joint),!anyDuplicated(joint$gene))
changes <- filter(joint,GST_by_position!=GST_nearest_gain)
print(changes %>% select(gene,n_tied,first_peak,position_peak,GST_nearest_gain,GST_by_position,cg_coordination))
print(with(joint,table(GST_by_position,gst_overlaps_dna)))
cat(sum(joint$n_tied>1L),"tied symbols,",sum(joint$gain_ambiguous),"with both statuses,",
    sum(!joint$aligned),"inconsistent annotations\n")
write_precise(changes,file.path(local_tables,"tie_switches.tsv"))
saveRDS(joint,file.path(local_tables,"joint_symbols.rds"))

# 4. The opportunity for a call can itself differ between groups.
# These medians motivated the exploratory balancing in 65ge07.
opportunities <- bind_rows(lapply(c("GST_nearest_gain","GST_by_position","GST_any_gain"),
  function(field) joint %>% group_by(gain=.data[[field]]) %>%
      summarise(flag=field,genes=n(),median_peaks=median(n),median_width=median(width_bp),
                median_CpGs=median(num_contexts),.groups="drop")))
print(opportunities)
write_precise(opportunities,file.path(local_tables,"gene_opportunities.tsv"))
cat("Saved",nrow(joint),"joint measurements and all candidate ties in",local_tables,"\n")
