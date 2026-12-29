# From research/R   Rscript verification/rna/check_65p06_07.R
source("verification/rna/meth_panel_checks.R")
source("65_methylation_panels/pool_fractions.R")
checks <- arrays <- list()
checks$direction <- check5("p1_direction_selected_vs_all",read5("gene_directions"),"mark")
checks$size <- check5("p1_significance_by_effect_bin",read5("effect_bins"),c("mark","abs_diff_bin_pp"))
quad <- read5("gene_quadrants")
# The historical symbol row only reported the fourth quadrant and
# marginal signs. Extra recovered values are left in the chapter.
quad[5,c(3,9:16)] <- NA
checks$quadrant <- check5("p1_quadrants_selected_vs_all",quad,"population",signed="rho_spearman")
checks$pair <- check5("p1_per_pair_distribution",read5("pair_directions"),c("mark","pair"))
checks$model <- check5("p1_edger_directions",read5("edge_directions"),"mark")
checks$null <- check5("p1b_within_genotype_coupling",read5("pool_contrasts"),"contrast")
checks$all <- check5("null_contrast_rho_all_pool_pairs",read5("all_pool_pairs"),c("a","b"),
                   original=second5,digits=5,signed="rho")
finish5(checks,"06_07")
panels <- read_npz(file.path(capture5,"panels.npz"))
raw <- read_npz(file.path(capture5,"verification.npz"),
    as.vector(outer(c("rm","rh"),c("q","diff","sig"),paste,sep="_")))
d <- read_panel_file("dmr_states.rds")
boots <- read_panel_file("gene_bootstrap.rds")
quadrant <- read_panel_file("quadrant_members.rds")
paired <- read4("cg_coordination_interval_calls.tsv.gz",file.path(replay5,"handoff"))
position <- function(z) do.call(paste,z[c("chrom","start","end","gene")])
i <- match(position(paired),position(quadrant$interval))
stopifnot(!anyNA(i),!anyDuplicated(i))
for (mark in marks) {
  data <- d[[paste0("gene_",mark)]]
  key <- paste0("bin_",mark_name[mark])
  arrays[[key]] <- part4(key,boots[[mark]]$bin-1L,panels[[key]])
  for (type in c("q","effect","paired")) {
    label <- paste(mark,type,sep="_")
    field <- switch(type,q=data$dmr_qvalue,effect=data$mod_difference,
               paired=quadrant$transferred[[if(mark=="mc") "m" else "h"]][i]/100)
    arrays[[label]] <- part4(label,field,panels[[label]],tol=1e-12,sign_test=TRUE,
                             cut=if(type=="q") .05)
  }
  for (f in c("q","diff","sig")) {
    name <- paste0(if(mark=="mc") "rm_" else "rh_",f)
    arrays[[name]] <- part4(name,quadrant[[paste0("ordered_",mark)]][[f]],raw[[name]])
  }
}
for (j in 1:4) {
  boot <- boots[[if (j<3) "mc" else "hmc"]]$boot[,if (j%%2L) 1 else 2]
  key <- paste0("keys",j)
  arrays[[key]] <- part4(key,boots$draws$labels,panels[[key]])
  index <- paste0("draws",j)
  arrays[[index]] <- part4(index,boots$draws$index-1L,panels[[index]])
  value <- paste0("values",j)
  arrays[[value]] <- part4(value,boot,panels[[value]],1e-12,sign_test=TRUE)
}
measured <- read_panel_file("pool_pair_ranks.rds")
arrays$eligible <- part4("analysis genes",measured$source_idx,panels$analysis)
old_counts <- read4("adult_genes_records.tsv.gz","../investigations/counts/results")
old_counts <- old_counts[old_counts$source_idx %in% panels$analysis,]
for (id in colnames(measured$mc)) for (mark in marks) {
  name <- paste(mark,id)
  arrays[[name]] <- part4(name,measured[[mark]][,id],within_pool(old_counts,id,mark))
}
edge <- edge_genes()
edge <- edge[edge$source_idx %in% panels$analysis,]
original <- read4("genes_sex_batch_models.tsv.gz","../investigations/counts/results")
original <- original[original$method=="edgeR" & original$source_idx %in% panels$analysis,]
id <- function(z) paste(z$source_idx,z$mark)
stopifnot(setequal(id(original),id(edge)))
edge <- edge[match(id(original),id(edge)),]
for (f in c("q","beta","delta")) arrays[[f]] <- part4(f,edge[[f]],panels[[paste0("model_",f)]],
   tol=if(f=="q") 1e-8 else 1e-9,relative=f=="q",sign_test=TRUE,cut=if(f=="q") .05)
arrays5(arrays,"06_07_inputs")
