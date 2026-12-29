# 29_me1_prediction/section_29mp03_predictable_units.R
# Does the association depend on gene length, selection or comparing places inside the same gene?
# Unit    one selected gene or coding block with explicit eligibility and analysis weight
# Inputs  29mp02 measured genes and 29c15 complete blocks
# Outputs 29_me1_prediction/tables/ membership tables, arm sizes, model definitions and chromosome resampling draws
# From research/R in mariner_env run
# Rscript 29_me1_prediction/section_29mp03_predictable_units.R

library(data.table)
setDTthreads(1L)
source("29_me1_prediction/model_terms.R")
out <- prediction_root
genes <- fread(file.path(out,"me1_gene_initial_features.tsv.gz"),dec=".")
blocks <- block_features("initial")
length_cut <- 100000L
expression_cut <- log2(100+.5)
autosomes <- paste0("chr",1:19)

# 29mp03.1  Contrast measured, expressed and unselected genes ----
# The measured set requires both me1 and adult me3 fits.
# The independent early-control screen uses P11–12 RNA only.
# Unselected long genes do not need an RNA observation.
selection <- genes[,.(id,name,chrom,gene_bp,retained_bp,paired_rna,expressed,p12_RNA_ctrl,
           me1_available=is.finite(me1_fit),adult_available=is.finite(adult_fit))]
selection[,measured:=me1_available & adult_available]
selection[,long:=measured & gene_bp>=length_cut & expressed]
selection[,short:=measured & gene_bp<length_cut & expressed]
selection[,p12_ctrl_long:=gene_bp>=length_cut & paired_rna & p12_RNA_ctrl>=expression_cut]
selection[,unselected_long:=gene_bp>=length_cut]
stopifnot(!anyNA(selection[,..gene_scopes]))
print(colSums(selection[,..gene_scopes]))
print(head(selection[p12_ctrl_long!=long,.(id,name,measured,p12_RNA_ctrl,expressed,p12_ctrl_long)]))
write_precise(selection,file.path(out,"gene_selection.tsv.gz"))
members <- lapply(gene_scopes,function(name) {
  rows <- which(selection[[name]])
  data.table(scope=name,row=rows,id=selection$id[rows],chrom=selection$chrom[rows],
             block=NA_integer_,weight=1/length(rows))
})

# 29mp03.2  Within each gene, allow at most one vote in total ----
# The first and last complete 25 kb blocks can mark different
# biology. Repeat after excluding both. Require at least two
# eligible positions in the same gene under each definition.
selected <- blocks[,.(id,name,chrom,block,expressed,internal,ordinal,n_full,bp)]
for (name in block_scopes) {
  keep <- selected$expressed
  if (name=="within_inner") keep <- keep & selected$internal
  rows <- which(keep)
  z <- selected[rows,.(id,chrom,block)]
  z[,row:=rows]
  z[,count:=.N,by=id]
  z <- z[count>=2L]
  z[,weight:=1/count]
  stopifnot(abs(sum(z$weight)-uniqueN(z$id))<1e-8)
  z[,weight:=weight/sum(weight)]
  z[,scope:=name]
  selected[,(name):=block %in% z$block]
  members[[length(members)+1L]] <- z[,.(scope,row,id,chrom,block,weight)]
}
write_precise(selected,file.path(out,"block_selection.tsv.gz"))
roster <- rbindlist(members,use.names=TRUE)
stopifnot(roster[!is.na(block),all(block==blocks$block[row] & id==blocks$id[row])],
          roster[is.na(block),all(id==genes$id[row])])
totals <- roster[,.(observations=.N,genes=uniqueN(id),chromosomes=uniqueN(chrom),weight=sum(weight)),by=scope]
stopifnot(all(totals$chromosomes==19L),max(abs(totals$weight-1))<1e-10)
print(totals)
write_precise(roster,file.path(out,"memberships.tsv.gz"))
saveRDS(roster,file.path(out,"memberships.rds"))

# 29mp03.3  Assign the model targets and choose chromosome samples ----
# Fit the same observations under each nested design. The
# 5,000 draws reweight the 19 held errors, without fitting a
# new model per draw. Column order is chr1, chr2, …, chr19.
studies <- rbindlist(lapply(c(gene_scopes,block_scopes),prediction_targets))
print(studies)
models <- list()
for (phase in phases) for (i in seq_len(nrow(studies))) {
  test <- studies[i]
  terms <- prediction_terms(test$scope,test$outcome,test$version,phase)
  fields <- vapply(terms$models,paste,collapse=",",FUN.VALUE="")
  models[[length(models)+1L]] <- cbind(phase=phase,test,endpoint=terms$endpoint,
                            model=names(fields),predictors=unname(fields))
}
write_precise(rbindlist(models),file.path(out,"model_terms.tsv"))
write_precise(studies,file.path(out,"prediction_studies.tsv"))
rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(306572L)
draws <- reticulate::py_to_r(rng$multinomial(19L,rep(1/19,19L),size=5000L))
colnames(draws) <- autosomes
stopifnot(all(rowSums(draws)==19L))
saveRDS(draws,file.path(out,"chromosome_draws.rds"))
cat("Saved",nrow(roster),"memberships across",nrow(studies),"comparisons in",out,"\n")
