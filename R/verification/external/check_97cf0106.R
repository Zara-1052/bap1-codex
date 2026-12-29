# Rscript verification/external/check_97cf0106.R
# All adult references are from the mariner_hi-c April release used by
# the lab figures. Require exact gene and test identifiers, directions,
# selections, integer cells and labels. Fifteen-digit text exports use
# 1e-13 relative tolerance. Allow 1e-11 on fitted model estimates and
# 1e-10 relative on small model probabilities for summation differences.
source("verification/core/compare.R")
suppressPackageStartupMessages(library(dplyr))
data.table::setDTthreads(2L)
out <- "97_conference/tables"
refs <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/biomodal/downstream/plots/visualizations/tables")
old <- function(name) read_tsv(file.path(refs,paste0(name,".tsv")))
new <- function(name) read_tsv(file.path(out,name))
checks <- list()
# 1. Chemistry and classification. Check every gene and both signs,
# including the original RNA subset. There are 8,371 paired calls.
joint <- new("rna_symbols.tsv.gz")
pairs <- old("coordinated_changes") %>% select(gene,mc_diff,mc_q,hmc_diff,hmc_q,coordinated_pattern,combined_effect)
current <- joint %>% transmute(gene,mc_diff=difference_M,mc_q=q_M,hmc_diff=difference_H,hmc_q=q_H,
                           coordinated_pattern=quadrant=="Q4",combined_effect=combined)
checks$coord <- compare_tables(current,pairs,"dual significant","gene",
        c("mc_diff","hmc_diff","mc_q","hmc_q","combined_effect"),rtol=1e-13)
states <- new("state_members.tsv.gz") %>% filter(pass_M) %>% transmute(gene,state=mc_state)
lookup <- old("dmr_chromatin_state_annotation") %>% transmute(gene,state=chromatin_state)
checks$state <- compare_tables(states,lookup,"state class","gene")
raw <- old("coordinated_rnaseq_expression") %>% mutate(quadrant=substr(quadrant,1,2))
rna <- joint %>% transmute(gene,mc_diff=difference_M,hmc_diff=difference_H,combined_effect=combined,quadrant,
    log2FC,padj,baseMean,expr_tier1=case_when(is.na(padj) | is.na(log2FC)~"No RNA-seq Data",
       padj<.05 & log2FC>0~"Up",padj<.05 & log2FC<0~"Down",TRUE~"Not Significant"),
    expr_tier2=case_when(is.na(padj) | is.na(log2FC)~"No RNA-seq Data",
       padj<.05 & log2FC>.3~"Up",padj<.05 & log2FC< -.3~"Down",TRUE~"Not DEG"))
checks$rna <- compare_tables(rna,raw,"expression","gene",
                            c("mc_diff","hmc_diff","combined_effect","log2FC","padj","baseMean"),rtol=1e-13)
peaks <- new("atac_symbols.tsv.gz") %>% filter(release=="v321",geometry=="as_printed") %>%
    transmute(gene,chr=chr_M,start=start_M,end=end_M,mod_difference=difference_M,dmr_qvalue=q_M,
              n_atac_up,n_atac_down,net_atac)
ref <- old("atac_gene_level_annotation")
checks$atac <- compare_tables(peaks,ref[names(peaks)],"ATAC counts","gene",c("mod_difference","dmr_qvalue"),rtol=1e-13)

# 2. One gene and one HOMER assignment per row. Check all 16,094 links.
links <- new("compartment_genes.tsv.gz") %>%
    transmute(gene_name=gene,chr,start,end,compartment,shift,mean_ctrl_pc1,difference,adj_pvalue,dist_to_tss,
              mc_sig=pass_M,hmc_sig=pass_H,mc_diff=points_M/100,hmc_diff=points_H/100)
archive <- old("compartment_gene_assignment")
checks$link <- compare_tables(links,archive[names(links)],"HOMER","gene_name",
         c("mean_ctrl_pc1","difference","adj_pvalue","mc_diff","hmc_diff"),rtol=1e-13)
original <- head(old("compartment_fisher_tests"),4)
checks$fisher <- compare_tables(new("compartment_tests.tsv"),original,"compartments","test",
                              names(original)[8:13],rtol=1e-13)

# 3. Compare the complete eligibility and nearest-peak records, then
# rebuild a second design directly from the two archived tables. Their
# printed estimates are tested against the independently fitted GLM.
eligibility <- filter(new("model_eligibility.tsv.gz"),in_legacy)
features <- old("dnmt3a_feature_matrix")
fields <- intersect(names(eligibility),names(features))
checks$feature <- compare_tables(eligibility[fields],features[fields],"legacy features","gene",
    c("baseline_mc","baseline_hmc","k119ub","cpg_density","log_gene_length","log_expression","mod_difference","dmr_qvalue"),
    rtol=1e-13)
raw <- old("diffbind_gene_level_all_marks")
chosen <- new("model_peaks.tsv.gz") %>%
    transmute(gene,mark,fold=Fold,fdr=FDR,n_peaks=peaks) %>%
    tidyr::pivot_wider(names_from=mark,values_from=c(fold,fdr,n_peaks),names_glue="{mark}_{.value}")
checked <- left_join(select(raw,gene),chosen,by="gene",relationship="one-to-one")
checks$nearest <- compare_tables(checked,raw[names(checked)],"nearest choices","gene",
                             grep("_fold$|_fdr$",names(checked),value=TRUE),rtol=1e-13)
folds <- c("atac_fold","k27ac_fold","k27me3_fold","k119ub_fold")
design <- features %>% select(gene,hyper_dmr) %>% inner_join(raw[c("gene",folds)],by="gene") %>%
    filter(if_all(all_of(folds),is.finite))
checks$design <- compare_tables(new("model_input.tsv.gz")[names(design)],design,"logistic input","gene",
                                folds,rtol=1e-13)
coefs <- filter(new("coefficients.tsv"),version=="as_printed",term!="(Intercept)")
published <- old("diffbind_logistic_model_coefficients")
fields <- intersect(names(coefs),names(published))
checks$coefs <- compare_tables(coefs[fields],published[fields],"log odds","term",
                               c("estimate","or","or_lower","or_upper","p_value"),rtol=1e-10)

# 4. Probe expression, dual memberships and cell identities at both ages.
gst <- new("overlap_bars.tsv")
legacy <- old("mecp2_dmr_overlap_summary")
overlap <- legacy %>% transmute(direction=if_else(DMR_Direction=="Hypermethylated","hyper","hypo"),
    probe=if_else(MeCP2_Direction=="MeCP2 Up","up","down"),n=Total_DMRs,hits=Overlap_Count,percent=Percentage)
checks$overlap <- compare_tables(gst,overlap,"probe overlaps",c("direction","probe"),"percent",rtol=1e-13)
test <- filter(new("overlap_tests.tsv"),name=="historical")
checks$old <- compare_tables(select(test,odds,p),transmute(head(legacy,1),odds=Fisher_OR,p=Fisher_pvalue),
    "duplicated events",numeric_fields=c("odds","p"),rtol=1e-13)
recorded <- old("77_aging_peak_summary") %>% transmute(genotype,
         direction=recode(status,UP="gain",DOWN="loss",NS="below"),n=count)
checks$age <- compare_tables(new("age_counts.tsv"),recorded,"age calls",c("genotype","direction"))
gene_list <- new("age_genes.tsv.gz") %>% filter(version=="v321",typed)
checks$universe <- compare_tables(select(gene_list,gene),select(old("demethylation_ratio_all_genes"),gene),
                                   "age universe","gene")
coord <- filter(gene_list,assigned,opposed)
checks$coord2 <- compare_tables(select(coord,gene),select(old("mecp2_coordinated_genes"),gene),"GST target","gene")
estimate <- new("age_enrichment.tsv") %>% filter(version=="v321",definition=="historical") %>%
    mutate(overlap_expected=round(overlap_expected,2)) %>% select(-version,-definition)
archive <- old("84_aging_methylation_overlap")
checks$age_test <- compare_tables(estimate,archive[names(estimate)],"mutant-only age comparison",
         numeric_fields=c("odds_ratio","ci_lower","ci_upper","p_value"),rtol=1e-13)
# Keep the four failures visible, including every discordant row. The
# raw q text and possible decimal conversions are tested separately in
# check_97cf0106b.R. Require all other fields to agree at original bounds.
source("shared/precision.R")
strict <- do.call(rbind,checks)
print(aggregate(cbind(changed,failed)~table,strict,sum))
write_precise(strict,"verification/external/97cf0106.tsv")
discrepancy <- function(analysis,observed,expected,field,mark) {
    stopifnot(!anyDuplicated(observed$gene),setequal(observed$gene,expected$gene))
    candidate <- observed[[field]]
    archived <- expected[[field]][match(observed$gene,expected$gene)]
    data.frame(analysis,gene=observed$gene,mark,candidate,archived) %>%
        filter(abs(candidate-archived)>abs(archived)*1e-13) %>%
        mutate(relative=candidate/archived-1,changed_call=(candidate<.05)!=(archived<.05))
}
exceptions <- bind_rows(discrepancy("dual significant",current,pairs,"mc_q","mc"),
              discrepancy("dual significant",current,pairs,"hmc_q","hmc"),
              discrepancy("ATAC counts",peaks,old("atac_gene_level_annotation"),"dmr_qvalue","mc"),
              discrepancy("legacy features",eligibility,features,"dmr_qvalue","mc"))
print(exceptions,digits=17)
write_precise(exceptions,"verification/external/97cf_q_exceptions.tsv")
known <- c("Arid1b","Cntn6","Fntb","Kcnd2","Plcl2","Ext1")
stopifnot(sum(strict$failed)==nrow(exceptions),!any(exceptions$changed_call),
          all(exceptions$gene %in% known),nrow(exceptions)==15L)
cat("Retained",sum(strict$failed),"strict q exceptions in",n_distinct(exceptions$gene),"genes\n")
