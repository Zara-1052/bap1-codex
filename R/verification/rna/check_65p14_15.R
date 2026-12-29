# From research/R   Rscript verification/rna/check_65p14_15.R
source("verification/rna/meth_panel_checks.R")
source("65_methylation_panels/logit_iterations.R")
v <- read_npz(file.path(capture5,"verification.npz"))
fits <- read_panel_file("spline_paths.rds")
status <- read5("spline_attempts")
g <- read_panel_file("gst_states.rds")
genes <- read_panel_file("assigned_gene_links.tsv.gz")
u <- genes[match(fits$gene_order,genes$gene),]
stopifnot(identical(fits$gene_order,u$gene))
checks <- failed <- list()
for (name in names(fits$fits)) {
  fit <- fits$fits[[name]]
  i <- fit$index+1L
  is_gene <- startsWith(name,"gene")
  pc <- if (is_gene) u$pc_broad[i] else g$pc_broad[i]
  adjust <- switch(name,m0=NULL,peak0=NULL,peak1=g$Conc_ctrl[i],peak2=g$Conc[i],m1=g$Conc[i],
      log(u$mecp2_n_peaks[i]))
  y <- if (!is_gene) g$mecp2_class[i]=="MeCP2 Down" else if(name=="gene0")
       u$GST_nearest_direction[i]=="loss" else u$GST_any_direction[i] %in% c("loss_only","both")
  inputs <- list(design=state_design(pc,adjust,if(is_gene) 4L else 6L),outcome=y,
                 idx=fit$index,iter=fit$iterations)
  estimates <- list(coef=fit$coef,CI=fit$CI,fitted=fit$probability)
  for (key in names(inputs)) {
    id <- paste(name,key,sep="_")
    checks[[id]] <- part4(id,inputs[[key]],v[[id]],tol=if(key=="design") 1e-12 else 0)
  }
  for (key in names(estimates)) {
    id <- paste(name,key,sep="_")
    item <- part4(id,estimates[[key]],v[[id]],1e-9,sign_test=key=="coef")
    if (fit$summary$converged) checks[[id]] <- item else failed[[id]] <- item
  }
  # These were the reported OR and Wald intervals, including the
  # attempts carrying ConvergenceWarning. Exclude them from inference.
  if(!fit$summary$converged) {
    expo <- exp(c(v[[paste0(name,"_coef")]][2],v[[paste0(name,"_CI")]][2,]))
    current <- unlist(fit$summary[c("OR","low","high")])
    checks[[name]] <- part4(paste(name,"reported decimals"),sprintf("%.3f",current),
                             sprintf("%.3f",expo))
  }
}
diagnostics <- do.call(rbind,failed)
write_precise(diagnostics,file.path(proof5,"65p14_nonconverged.tsv"))
print(diagnostics)
d <- read_panel_file("domain_membership.rds")$lab
for (name in c("domains","clusters","domain_cells","domain_or","cluster_digest")) {
  observed <- switch(name,domains=d$assignments$intervals$domain,clusters=d$assignments$peaks$domain,
               domain_cells=as.matrix(d$cells[c("down","ns")]),domain_or=d$draws$ratio,
               cluster_digest=d$summary$sha256)
  checks[[name]] <- part4(name,observed,v[[name]],tol=if(name=="domain_or") 1e-12 else 0)
}
arrays5(checks,"14_15")
