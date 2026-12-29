# 13_cell_state/section_13b_sorted_nuclei.R
# Does an independent adult sorted-nucleus panel support the marker changes?
# Unit    A class-specific RNA score per animal and gene CPM per sorted library
# Inputs  Xu 2018 published mouse specificity ranks, counts and metadata,
#         10d-e, 11a,c,d and the fixed regulator list
# Outputs 13_cell_state/tables/xu_reference_*.tsv
# From research/R in mariner_env run   Rscript 13_cell_state/section_13b_sorted_nuclei.R

source("13_cell_state/marker_counts.R")
reference <- "/data2/codex/work/retained/rna/reference"
rna <- "10_rna/tables"
workbooks <- "11_workbooks/tables"
out <- "13_cell_state/tables"
dir.create(out,recursive = TRUE,showWarnings = FALSE)
sources <- c("adult","adult_te","p12_tads","p12_early_modality",
             "salmon_p12_original_only","salmon_p12","salmon_adult")
panel_sizes <- c(50L,100L,200L)
write_tsv <- function(x,label) {
  write.table(x,file.path(out,paste0(label,".tsv")),sep = "\t",quote = FALSE,row.names = FALSE)
  cat(sprintf("%s   %d rows\n",label,nrow(x)))
}

# 13b.1  Select marker genes without seeing Bap1 effects
# Low specificity ranks identify stronger markers. Break ties by gene name.
rank <- read.delim(file.path(reference,"xu_si_mouse.tsv"))
classes <- setdiff(names(rank),"Gene")
stopifnot(!anyDuplicated(rank$Gene),length(classes) == 6L)
panels <- list()
for (size in panel_sizes) for (cell in classes) {
  top <- order(rank[[cell]],rank$Gene)[seq_len(size)]
  panels[[paste(cell,size)]] <- data.frame(cell_class = cell,top_n = size,
                                          gene_symbol = rank$Gene[top],si_rank = rank[[cell]][top])
}
signature <- do.call(rbind,panels)
print(head(panels[["Granule 100"]]))
write_tsv(signature,"xu_reference_marker_signatures")

# 13b.2  Apply the same detectability rule as 13a
# Every source is tested separately. Require at least five eligible genes
# for a score. Record all 50, 100 and 200 candidates before this filter.
tested <- scores <- effects <- list()
for (label in sources) {
  input <- marker_libraries(label,rna,workbooks)
  m <- input$metadata
  formula <- if ("stratum" %in% names(m)) y ~ stratum + condition else
    if ("age" %in% names(m)) y ~ sex + age + condition else y ~ sex + condition
  for (size in panel_sizes) for (cell in classes) {
    panel <- panels[[paste(cell,size)]]
    values <- marker_panel(input$counts,panel$gene_symbol)
    tested[[length(tested)+1L]] <- data.frame(source = label,panel,eligible = values$eligible)
    if (sum(values$eligible) < 5L) next
    m$y <- values$score
    scores[[length(scores)+1L]] <- data.frame(source = label,cell_class = cell,top_n = size,
       sample = m$sample,condition = m$condition,score = m$y,n_markers = sum(values$eligible))
    unadjusted <- marker_effect(lm(y ~ condition,m))
    adjusted <- marker_effect(lm(formula,m))
    effects[[length(effects)+1L]] <- data.frame(source = label,cell_class = cell,top_n = size,
       n_markers = sum(values$eligible),model = c("unadjusted","adjusted"),rbind(unadjusted,adjusted))
  }
}
estimates <- do.call(rbind,effects)
# BH is applied within a source, panel size and adjustment choice.
family <- with(estimates,interaction(source,top_n,model,drop = TRUE))
estimates$padj_classes <- ave(estimates$pvalue,family,FUN = function(x) p.adjust(x,"BH"))
print(subset(estimates,cell_class == "Granule" & model == "adjusted" & top_n == 100))
write_tsv(estimates,"xu_reference_signature_effects")
write_tsv(do.call(rbind,scores),"xu_reference_signature_scores")
write_tsv(do.call(rbind,tested),"xu_reference_marker_eligibility")

# 13b.3  Direct abundance context from all 27 reference libraries
# The published Figure 1 notebook specifies classes and methods in column
# order. Keep GFP and antibody samples separate, including the unsplit oligo
# sample for descriptive context. Whole-gene counts differ from Salmon.
reference_counts <- read.delim(file.path(reference,"xu_mouse_gfp_antibody_counts.tsv"),
                               row.names = 1,check.names = FALSE)
classes_in_order <- c(rep("Granule",3),rep("Purkinje",4),rep("Bglia",4),rep("Granule",3),
                      rep("Purkinje",3),rep("Basket",3),rep("Astrocyte",2),
                      "Oligo_all",rep("Oligo",2),rep("OPC",2))
stopifnot(ncol(reference_counts) == 27L,length(classes_in_order) == 27L)
metadata <- data.frame(sample = names(reference_counts),cell_class = classes_in_order,
                       sorting_method = rep(c("GFP","Ant"), c(11L,16L)))
write_tsv(metadata,"xu_reference_sample_metadata")
cpm <- sweep(as.matrix(reference_counts),2,colSums(reference_counts),"/") * 1e6
main <- read.delim(file.path(rna,"candidate_gene_list.tsv"))$gene_symbol
regulators <- read.delim("../investigations/rna/tables/tet_regulator_candidates.tsv")$gene_symbol
candidates <- unique(c(main,"Eomes","Hcrtr2","Gabra6","Grin2c","Mki67",regulators))
missing <- setdiff(candidates,rownames(cpm))
cat("Absent candidates",toString(missing),"\n")
groups <- unique(metadata[c("cell_class","sorting_method")])
groups <- groups[order(groups$cell_class,groups$sorting_method,method = "radix"), ]
context <- list()
for (gene in intersect(candidates,rownames(cpm))) {
  for (i in seq_len(nrow(groups))) {
    cell <- groups$cell_class[i]
    method <- groups$sorting_method[i]
    chosen <- metadata$cell_class == cell & metadata$sorting_method == method
    values <- cpm[gene,chosen]
    context[[length(context)+1L]] <- data.frame(gene_symbol = gene,cell_class = cell,sorting_method = method,
        n_libraries = length(values),mean_whole_gene_CPM = mean(values),min_CPM = min(values),max_CPM = max(values))
  }
}
context <- do.call(rbind,context)
print(subset(context,gene_symbol == "Dnmt1" & sorting_method == "Ant"))
write_tsv(context,"xu_reference_candidate_context")
