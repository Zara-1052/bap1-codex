# From research/R   Rscript verification/rna/check_65gs11.R
source("verification/rna/gst_checks.R")
source("65_gst_scale/signal_grid.R")
checks <- arrays <- list()
for (g in c("ctrl","mut")) {
  pool <- if (g=="ctrl") "pooled_MeCP2Ctrl" else "pooled_MeCP2Mut"
  d <- subset(read_scale("pooled_by_bin.tsv"),pooled==pool)
  checks[[g]] <- check_gst(old_scale,paste0("pooled_provenance_",g,".tsv"),d,"candidate",tol=1e-10)
}
checks$pool <- check_gst(old_scale,"v_pooled_provenance.tsv",read_scale("pooled_by_gene.tsv"),
                          c("pooled","candidate"),TRUE,tol=1e-10)
checks$values <- check_gst(old_scale,"genebody_per_gene.tsv.gz",read_scale("genebody_per_gene.tsv.gz"))
original <- function(file) subset(read_scale(file),endpoint=="original")
checks$summary <- check_gst(old_scale,"genebody_summary.tsv",original("genebody_summary.tsv"),
        c("scale","batch","grouping","group"),tol=1e-10,signs="median_log2_mut_over_ctrl")
checks$pools <- check_gst(old_scale,"genebody_pooled_variants.tsv",original("genebody_pooled_variants.tsv"),
        c("kind","pool"),tol=1e-10,signs="median")
checks$exact <- check_gst(old_scale,"v_genebody_summary.tsv",original("exact_width_summary.tsv"),
        c("scale","pool"),TRUE,tol=1e-10,signs="median")
checks$methyl <- check_gst(old_scale,"v_sec65e.tsv",subset(original("methylation_group_means.tsv"),measurement=="native"),
            "meth",TRUE)
checks$noise <- check_gst(old_scale,"v_genebody_noise.tsv",original("genebody_noise.tsv"),
        c("batch","kind","A","B"),TRUE,tol=1e-10,signs="median")
checks$single <- check_gst(old_scale,"v_genebody_perm.tsv",original("gene_permutation_summary.tsv"),
           "batch",TRUE,tol=1e-10)
checks$joint <- check_gst(old_scale,"v_genebody_perm_strat.tsv",original("gene_stratified.tsv"),
          "statistic",TRUE,tol=1e-10,hits=c("p_one_sided","p_two_sided"))
checks$neuronal <- check_gst(old_scale,"neuronal_contrast.tsv",original("neuronal_contrast.tsv"),
          c("batch","scale"),tol=1e-10,signs="difference")
symbols <- unique(read.delim(file.path(lab_tables,"72_neuronal_gene_set_go_derived.tsv"))$gene)
membership <- read_scale("neuronal_membership.tsv.gz")
arrays$neuronal <- part4("full neuronal membership",membership$neuronal,membership$gene %in% symbols)
s <- read_scale("neuronal_scaling.tsv")
arrays$common <- part4("same multiplier within genotype",s$common,s$rpkm,1e-12)
# Restore every balanced adult assignment independently as a binary
# group vector and compare with the saved chromosome-agnostic labels.
lib <- subset(gst_libraries(),stage=="adult")
both <- read_scale("gene_permutations.tsv")
together <- read_scale("gene_assignments.tsv.gz")
for (endpoint in c("original","restored")) {
  grid <- together[together$endpoint==endpoint,]
  stopifnot(nrow(grid)==3024L,!anyDuplicated(grid[c("april","july","september")]),sum(grid$is_observed)==1)
  value <- matrix(0,nrow(grid),3)
  for (date in c("250917","250724","260404")) {
    d <- lib[lib$batch==date,]
    a <- both[both$endpoint==endpoint & both$batch==date,]
    b <- as.matrix(expand.grid(rep(list(c(FALSE,TRUE)),nrow(d))))
    b <- b[rowSums(b)==nrow(d)/2,,drop=FALSE]
    ids <- apply(b,1,function(i) paste(d$track[i],collapse=","))
    arrays[[paste(endpoint,date)]] <- part4(paste(endpoint,date,"mutant labels"),
               sort(a$mutant),sort(ids))
    column <- switch(date,"250917"="september","250724"="july","260404"="april")
    value[,match(date,c("250917","250724","260404"))] <- a$value[grid[[column]]]
    stopifnot(a$observed[grid[[column]][grid$is_observed]])
  }
  arrays[[endpoint]] <- part4(paste(endpoint,"all stratified assignments"),grid$S_mean,rowMeans(value),1e-12)
}
finish_arrays(arrays,"s11_labels")
finish_gst(checks,"s11")
