# From research/R   Rscript verification/rna/check_65p08_09.R
suppressPackageStartupMessages(library(dplyr))
source("verification/rna/meth_panel_checks.R")
source("65_methylation_panels/state_tables.R")
checks <- arrays <- list()
lab <- read5("section10")
old <- read4("chromatin_state_summary.tsv",lab_tables)
checks$lab <- compare_sheet(lab,old,"Section 10","chromatin_state")
counts <- transmute(lab,Hypermethylated=count_Hypermethylated,Hypomethylated=count_Hypomethylated,
                    chromatin_state)
checks$subset <- compare_sheet(counts,read4("section10_reproduction_counts.tsv",issued5),
  "Selected per state","chromatin_state")
names(counts) <- c("Hyper","Hypo","state")
checks$counts <- compare_sheet(counts,read4("section10_counts_reimplemented.tsv",second5),
  "Independent section 10","state")
full <- read5("states_all")
checks$tested <- check5("p2_state_tables_all_tested",full,c("unit","mark","chromatin_state"))
verifier <- full %>% filter(mark=="5mC",unit %in% units[1:2],chromatin_state %in% state_order[c(1,2,7)]) %>%
  transmute(unit=if_else(unit==units[1],"gene body","promoter 1kb"),state=chromatin_state,
    n_tested,sig_up=n_sig_up,sig_down=n_sig_down,pct_up_of_tested=pct_sig_up_of_tested,
    pct_down_of_tested=pct_sig_down_of_tested,pct_up_among_sig=.data[["pct_up_among_sig (lab metric)"]],
    mean_pp=mean_diff_pp_all,median_pp=median_diff_pp_all)
checks$verifier <- check5("state_tables_all_tested_reimplemented",verifier,c("unit","state"),second5,4L)
checks$strata <- check5("p2_genebody_states_by_cpg_quintile",read5("cpg_quintiles"),
                        c("cpg_quintile","chromatin_state"))
checks$crosswalk <- check5("p2_genebody_vs_promoter_state",read5("state_crosswalk_symbol"),"gene_body_state")
checks$contrasts <- check5("p2_active_vs_repressed_bootstrap",read5("state_contrasts"),
        c("unit","mark","contrast"),signed=c("estimate","chrom_boot_lo","chrom_boot_hi"))
checks$pools <- check5("p2_genebody_states_pool_level",read5("gene_pool_states"),"chromatin_state")
checks$prom <- check5("p2b_promoter_state_per_pair",read5("promoter_pool_states"),c("mark","promoter_state","pair"))
finish5(checks,"08_09")

# Complete membership of the original and independently sorted joins.
source <- read_npz(file.path(capture5,"panels.npz"))
v <- read_npz(file.path(capture5,"verification.npz"),c("vp_gene","vp_prom"))
arrays$quintiles <- part4("CpG quintiles",read_panel_file("cpg_groups.rds")$id-1,source$cpg5)
draws <- read_panel_file("gene_bootstrap.rds")$draws
resampled <- do.call(cbind,read_panel_file("state_draws.rds"))
for (j in 5:16) {
  key <- paste0("keys",j)
  arrays[[key]] <- part4(key,draws$labels,source[[key]])
  index <- paste0("draws",j)
  arrays[[index]] <- part4(index,draws$index-1L,source[[index]])
  value <- paste0("values",j)
  arrays[[value]] <- part4(value,resampled[,j-4],source[[value]],1e-12,sign_test=TRUE)
}
links <- read_panel_file("gene_pool_links.tsv.gz")
arrays$genes <- part4("State count join",links$source_idx,source$state_join)
sorted <- read4("gene_states_reimplemented.tsv",second5)
qorder <- links$source_idx[match(sorted$gene,links$name)]
arrays$ordered <- part4("Independent count join",qorder[!is.na(qorder)],v$vp_gene)
promoter <- read_panel_file("promoter_join.rds")
for (mark in marks) {
  z <- promoter[[mark]]
  arrays[[mark]] <- part4(mark,z$key$start,source[[paste0(mark,"_prom_idx")]])
  release <- read.delim(fraction_file("promoters",mark),check.names=FALSE)
  sampled <- release[z$key$extract_row,]
  stopifnot(all(paste0("chr",sampled$Chromosome)==z$key$chr),
    all(sampled$Start==z$key$start),all(sampled$End==z$key$end))
  fields <- paste0(colnames(z$y),"_num_",mark,"_region_frac")
  arrays[[paste(mark,"fractions")]] <- part4(paste(mark,"fractions"),z$y,as.matrix(sampled[fields]))
}
arrays$prom <- part4("Independent promoter join",promoter$mc$key$start,v$vp_prom)
truth <- read_panel_file("promoter_links.tsv.gz")
has <- !is.na(truth$promoter_state)
stopifnot(all(truth$chr==truth$p_chr),all(truth$p_start==truth$end | truth$p_end==truth$start))
arrays$own <- part4("Validated promoter interval",
  truth$promoter_state[has],promoter$mc$key$chromatin_state[match(
  paste(truth$p_chr[has],truth$p_start[has],truth$p_end[has]),
  with(promoter$mc$key,paste(chr,start,end)))])
arrays5(arrays,"08_09_inputs")
