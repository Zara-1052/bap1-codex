# 65_gst_genes/section_65gg03_gene_effects.R
# Can the closest GST peak have a different sign from the weighted mean?
# Unit    An annotated peak, then one summary per assigned symbol.
# Inputs  66q1 all adult GST tests, 65p02 nearest candidates and all-symbol table.
# Outputs 65_gst_genes/tables/{assigned_peaks,assigned_genes}.tsv.gz and weight_limits.tsv.
# From research/R run
# Rscript 65_gst_genes/section_65gg03_gene_effects.R

suppressPackageStartupMessages(library(data.table))
source("65_gst_genes/gene_inputs.R")
peaks <- as.data.table(gst_input())
candidates <- read_panel_file("nearest_candidates.tsv.gz")
all_assigned <- read_panel_file("mecp2_gene_level_all_assigned.tsv.gz")
inspect <- "Plcb1"

# 1. One FDR decision belongs to one peak. Use the nearest peak in
# source order when several assigned loci tie in absolute distance.
assigned <- peaks[!is.na(SYMBOL) & nzchar(SYMBOL)]
assigned[, nearest:=input_row %in% candidates$input_row[candidates$chosen]]
assigned[, up:=FDR<threshold & Fold>0]
assigned[, down:=FDR<threshold & Fold<0]
print(assigned[SYMBOL==inspect,.(input_row,distanceToTSS,Fold,FDR,nearest,up,down)])
chosen <- assigned[nearest==TRUE,.(SYMBOL,nearest_fold=Fold,nearest_fdr=FDR,
                                   nearest_annotation=annotation,distanceToTSS)]
stopifnot(!anyDuplicated(chosen$SYMBOL),setequal(chosen$SYMBOL,all_assigned$gene))

# 2. Conc is already log2. Setting nonpositive values to zero drops
# those peaks from the old weighted summary. Exponentiating first
# instead gives every peak a positive weight. Neither weighting is a
# test for total binding at the gene.
assigned[, old_weight:=pmax(Conc,0)]
assigned[, linear_weight:=2^Conc]
weights <- assigned[,.(num_up=sum(up),num_down=sum(down),num_peaks=.N,
       mean_fold=mean(Fold),old_weight=sum(old_weight),old_numerator=sum(Fold*old_weight),
       linear_weight=sum(linear_weight),linear_numerator=sum(Fold*linear_weight),
       linear_ctrl=sum(2^Conc_ctrl),linear_mut=sum(2^Conc_mut)),by=SYMBOL]
genes <- merge(weights,chosen,by="SYMBOL")
genes[, weighted_log_fold:=fifelse(old_weight>0,old_numerator/old_weight,NA_real_)]
genes[, weighted_linear_fold:=linear_numerator/linear_weight]
genes[, peak_aggregate_log_ratio:=log2(linear_mut/linear_ctrl)]
cat(sum(peaks$Conc<=0),"nonpositive log concentrations and",sum(genes$old_weight==0),
    "symbols without an old weight\n")
write_precise(genes[old_weight==0],file.path(gene_out,"weight_limits.tsv"))

# 3. Retain an explicit category for gains and losses in the same
# gene. The closest-peak call can only have one direction.
genes[, classes_any:=fcase(num_up>0 & num_down>0,"both",num_up>0,"up_only",
                           num_down>0,"down_only",default="below_threshold")]
genes[, classes_nearest:=fcase(nearest_fdr<threshold & nearest_fold>0,"up_only",
                 nearest_fdr<threshold & nearest_fold<0,"down_only",default="below_threshold")]
i <- match(genes$SYMBOL,all_assigned$gene)
stopifnot(all(genes$num_peaks==all_assigned$mecp2_n_peaks[i]),
          all(abs(genes$weighted_linear_fold-all_assigned$mecp2_weighted_fold[i])<1e-12))
print(genes[SYMBOL==inspect])
print(with(genes,table(classes_nearest,classes_any)))
write_precise(assigned[,.(SYMBOL,input_row,distanceToTSS,nearest,up,down,Fold,FDR,
       Conc,old_weight,linear_weight)],file.path(gene_out,"assigned_peaks.tsv.gz"))
write_precise(genes,file.path(gene_out,"assigned_genes.tsv.gz"))
cat("Saved",nrow(assigned),"peaks and",nrow(genes),"gene estimates in",gene_out,"\n")
