# 46_ring_dna/section_46v_continuous_panel.R
# Can the writer and its product separate DNA responses across all tested sites?
# Unit: one summit, two alternative library assignments and one chromosome fold.
# Inputs: 46k and p measurements, 34c neighboring RNA and 10 adult RNA.
# Outputs: 46_ring_dna/tables/continuous_{panel.rds,groups.tsv.gz,designs.tsv}
# Working directory: research/R
# Rscript 46_ring_dna/section_46v_continuous_panel.R

suppressPackageStartupMessages(library(dplyr))
source("46_ring_dna/continuous_design.R")
source("shared/decimal_input.R")
tables <- "46_ring_dna/tables"
sites <- readRDS(file.path(tables,"properties.rds"))
bins <- as.data.frame(readRDS("34_regional/tables/rna25_coverage.rds"))
genes <- tsv_decimal("10_rna/tables/salmon_adult_adjusted_genes.tsv",
    c("gene_id_unversioned","chrom","strand","baseMean","log2FoldChange","lfcSE"))
activity <- tsv_decimal(file.path(tables,"normal_features.tsv.gz"),c("center","P20","P21","P7","P10","P14"))
np <- reticulate::import("numpy",convert=FALSE)
data.table::setDTthreads(1L)

# 1. Regional RNA covers the containing 25 kb bin. A nearest gene can
# contribute to the extra sensitivity only with a matched locus and strand.
stopifnot(!anyDuplicated(bins[c("chrom","start")]),!anyDuplicated(genes$gene_id_unversioned),
          all(sites$center==activity$center))
i <- match(paste(sites$chrom,sites$center%/%25000L*25000L),paste(bins$chrom,as.integer(bins$start)))
j <- match(sites$nearest_ensembl,genes$gene_id_unversioned)
valid <- !is.na(j) & sites$nearest_clean & genes$chrom[j]==sites$chrom & genes$strand[j]==sites$nearest_strand
print(table(matched=!is.na(j),valid,useNA="always"))
j[!valid] <- NA_integer_
regional <- bins[i,c("cov_log","cov_change","near_100_change","near_500_change")]
regional$gene_base <- log2(genes$baseMean[j]+1)
regional$gene_rna <- genes$log2FoldChange[j]
regional$gene_se <- genes$lfcSE[j]
x <- bind_cols(sites,activity[-1],regional)
log_offset <- function(value) array_from_file(np$log1p(np$array(as.numeric(value))))
x$log_cpg <- log_offset(x$cpg)
x$log_tss <- log_offset(x$tss_dist)
x$log_cgi <- log_offset(x$distance_island)
x$log_coding <- log_offset(x$tss_dist_coding)

# 2. Preserve the original decimal handoff for PC1 values used in tree
# partitions. Apply the same locus mask as the primary context table.
pc_path <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"hic/Homer_ref/adult_compartments.txt")
source <- tsv_decimal(pc_path,c(1L,2L,19:24))
names(source) <- c("chrom","start",paste0("control",1:3),paste0("mutant",1:3))
control <- (source$control1+source$control2+source$control3)/3
mutant <- (source$mutant1+source$mutant2+source$mutant3)/3
pc <- reparse_decimal(data.frame(mean=control,change=mutant-control))
# Use integer keys on both sides. Formatting the same coordinate as
# "17000000" versus "1.7e+07" would incorrectly produce a missing bin.
at <- match(paste(x$chrom,as.integer(x$center%/%25000L*25000L)),
            paste(source$chrom,as.integer(source$start)))
use <- !is.na(x$pc_adult_c)
stopifnot(!anyNA(at[use]),max(abs(x$pc_adult_c[use]-pc$mean[at[use]]))<1e-13)
x$pc_adult_c[use] <- pc$mean[at[use]]
use <- !is.na(x$pc_adult_d)
x$pc_adult_d[use] <- pc$change[at[use]]

# 3. Divide by chromosome number modulo five. No training fold shares
# a chromosome with the sites it predicts. Preserve all ten populations.
x$fold <- as.integer(sub("chr","",x$chrom))%%5L
groups <- continuous_groups(x)
members <- bind_cols(x[c("panel","row","chrom","center","fold")],as.data.frame(groups))
print(colSums(members[names(groups)]))
saveRDS(x,file.path(tables,"continuous_panel.rds"),compress=FALSE)
data.table::fwrite(members,file.path(tables,"continuous_groups.tsv.gz"),sep="\t")
designs <- list()
for (panel in names(groups)) for (stage in c("early","baseline","post","extended"))
  for (source in c("all","earlier","split0","split1","unique","track")) for (select in 1:2) {
    tree <- panel %in% c("RING","H2A","H2A_gain_tested") && source %in% c("all","earlier") &&
            stage %in% c("baseline","extended")
    if (endsWith(panel,"_gene") && stage!="extended") next
    if (source %in% c("track","unique") && stage %in% c("early","post")) next
    specs <- continuous_variables(stage,source,select,endsWith(panel,"_gene"))
    variables <- unlist(specs,use.names=FALSE)
    complete <- groups[[panel]] & complete.cases(x[variables])
    designs[[length(designs)+1L]] <- data.frame(panel,stage,source,select,evaluate=3L-select,tree,
         source_n=sum(groups[[panel]]),n=sum(complete),predictors=length(specs$x),
         excluded=sum(groups[[panel]] & !complete))
  }
designs <- bind_rows(designs)
print(count(designs,panel,stage,tree))
data.table::fwrite(designs,file.path(tables,"continuous_designs.tsv"),sep="\t")
cat(nrow(designs),"linear and",sum(designs$tree),"tree designs in",tables,"\n")
