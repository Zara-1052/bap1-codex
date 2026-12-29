# Rscript verification/rna/probe_65gg_auc.R in cleave from research/R.
# Inspect how response probabilities and exported predictor precision
# affect ties. All outcomes come from the independently rebuilt matrices.
library(pROC)
d <- readRDS("65_gst_genes/tables/predictor_populations.rds")
for (analysis in c("23","24")) {
  x <- d[[paste0("model",analysis)]]
  form <- if (analysis=="23") significant~wt_hmc else hyper_dmr~baseline_hmc+atac_count
  formula_terms <- all.vars(form)
  for (ordering in c("initial","table","alphabetic","reverse")) {
    m <- switch(ordering,initial=x,table=x[match(intersect(d[[paste0("export",analysis)]]$gene,x$gene),x$gene),],
                       alphabetic=x[order(x$gene),],reverse=x[nrow(x):1,])
    for (digits in c("full","printed")) {
       h <- formula_terms[2]
       if (digits=="printed") m[[h]] <- as.numeric(sprintf("%.15g",m[[h]]))
       fit <- glm(form,data=m,family=binomial())
       y <- m[[formula_terms[1]]]
       for (score in c("predicted","direct","linear")) {
         p <- switch(score,predicted=predict(fit,type="response"),
                     direct=predict(fit,newdata=m,type="response"),
                     linear=predict(fit,newdata=m,type="link"))
         a <- as.numeric(pROC::auc(pROC::roc(y,p,quiet=TRUE)))
         cat(analysis,ordering,digits,score,sprintf("%.15g",a),length(unique(p)),"\n")
       }
    }
  }
}
print(sessionInfo())
