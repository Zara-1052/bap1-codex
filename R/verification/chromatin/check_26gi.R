# Rscript verification/chromatin/check_26gi.R
# Compare every coordinate and eligibility rule. Require the historical
# float32 readability means at their supplied precision. QR and clustered
# estimates allow 1e-10 absolute for different least-squares reductions.
# The independently quantified RNA experiment has no assumed tolerance.
source("verification/chromatin/compare_printed.R")
source("shared/precision.R")
maps <- "26_background/tables/maps"
rna <- "26_background/tables/rna"
u <- "../investigations/ub_composition/results"
out <- "verification/chromatin"
table <- function(folder,name) fread(file.path(folder,paste0(name,".tsv")),na.strings=c("NA",""))
for (k in c("map_pc1","map_gc")) {
  x <- table(maps,k)
  y <- table(u,k)
  quantities <- setdiff(names(x),c("chrom","mb","q","ntss"))
  compare_tables(paste0("26g_",k),x,y,c("chrom","mb"),quantities,1e-11)
}
model <- table(maps,"map_gc_models")
stopifnot(model$rank[1]==3L,round(model$R2[1],3)==.128,model$R2[1]==model$R2[2])
x <- table(maps,"map_density_residual")
compare_tables("26h_density",x,table(u,"map_density_residual"),"map_dates",
               setdiff(names(x),c("map_dates","n_bins")),1e-10)
group <- table(maps,"pc_strata")
stopifnot(all(group$n==c(469,468,469,468,469)),all(round(group$rho_change,3)==c(.499,.464,.255,-.077,.070)))

# The original source label frac_down_sig actually counted any direction.
# Compare that field and the two true directional fractions directly.
get_membership <- function(folder) fread(file.path(folder,"quintile_membership.tsv.gz"),na.strings="NA")
labels <- c(basic="ub_map + loglen + logbm")
labels["neighborhood"] <- paste0(labels["basic"]," + np.log1p(n_ac) + np.log1p(n_ubup)")
labels["compartment"] <- paste0(labels["neighborhood"]," + adult_ctrl + adult_change")
labels["own"] <- paste0(labels["compartment"]," + own_any")
labels["full"] <- paste0(labels["own"]," + C(chrom)")
for (method in c("isolated","connected")) {
  path <- if(method=="connected") rna else file.path(rna,"isolated")
  q <- table(path,"map_rna_quintiles")
  historical <- q[,.(map_q,n,mean_lfc,frac_down_sig=frac_significant,median_len_kb,map,frac_down,frac_up)]
  compare_tables(paste0("26i_quintile_",method),historical,table(u,"map_rna_quintiles"),"map_q",
                 names(historical)[-(1:2)],1e-11)
  stopifnot(all(q$n_any==q$n_up+q$n_down),all(q$n_up==q$historical_overcount))
  main <- table(path,"clustered_slopes")[rule=="reported"]
  z <- main[map=="all" & model!="no_local",
            .(model=unname(labels[model]),n,ub_map_coef=estimate,se,own_any_coef)]
  compare_tables(paste0("26i_adjusted_",method),z,table(u,"map_rna_adjusted"),"model",
                 c("ub_map_coef","se","own_any_coef"),1e-10)
  simple <- main[map!="all" & model %in% c("basic","region"),
                 .(map,model=ifelse(model=="region","full","basic"),n,coef=estimate,se)]
  compare_tables(paste0("26i_intergenic_",method),simple,table(u,"map_intergenic_rna"),c("map","model"),
                 c("coef","se"),1e-10)
  own <- main[map!="all" & model %in% c("full","no_local"),
            .(map,genes=ifelse(model=="full","all genes","no own ub-up within 5 kb"),n,coef=estimate,se)]
  compare_printed(paste0("26i_own_",method),own,table(u,"map_intergenic_rna_own"),c("map","genes"),"%.4f",c("coef","se"))
  excluded <- main[map=="all" & model=="no_local"]
  stopifnot(excluded$n==14865L,round(excluded$estimate,4)==-.2526,round(excluded$se,4)==.0496)
}
joined <- get_membership(rna)
key <- c("gene_id","gene_symbol","chrom","start","end","mb","expr_q","len_q","map_q","significant")
compare_tables("26i_membership",joined[,..key],get_membership(file.path(rna,"isolated"))[,..key],"gene_id")
# Compare the exact design memberships and score-matrix covariance,
# independent of a change to FASTQ quantification.
models <- readRDS(file.path(rna,"clustered_models.rds"))
other <- readRDS(file.path(rna,"isolated/clustered_models.rds"))
fresh <- readRDS(file.path(rna,"requantified/clustered_models.rds"))
audit <- list()
for (name in names(models)) {
  a <- models[[name]]
  b <- other[[name]]
  new <- fresh[[name]]
  stopifnot(identical(a$genes,b$genes),identical(a$terms,b$terms),identical(a$clusters,b$clusters),
            max(abs(a$covariance-b$covariance))<1e-10)
  audit[[name]] <- data.table(model=name,rows=length(a$genes),columns=a$rank,clusters=uniqueN(a$clusters),
      covariance_error=max(abs(a$covariance-b$covariance)),
      prior=a$result[term=="ub_map",estimate],new=new$result[term=="ub_map",estimate],
      prior_se=a$result[term=="ub_map",se],new_se=new$result[term=="ub_map",se],
      added=length(setdiff(new$genes,a$genes)),removed=length(setdiff(a$genes,new$genes)))
}
report <- rbindlist(audit)
report[,change:=new-prior]
print(report[,.(models=.N,max_shift=max(abs(change)),sign_changes=sum(sign(prior)!=sign(new)))])
write_precise(report,file.path(out,"26i_quantification.tsv"))
a <- joined[,.(gene_id,log2FoldChange,significant,map_q,expr_q,len_q)]
b <- get_membership(file.path(rna,"requantified"))[,.(gene_id,log2FoldChange,significant,map_q,expr_q,len_q)]
t <- merge(a,b,by="gene_id",all=TRUE,suffixes=c("_model","_requantified"))
t[,in_both:=is.finite(log2FoldChange_model) & is.finite(log2FoldChange_requantified)]
t[,threshold_changed:=in_both & significant_model!=significant_requantified]
t[,effect_changed_sign:=in_both & sign(log2FoldChange_model)!=sign(log2FoldChange_requantified)]
print(t[,.(common=sum(in_both),added=sum(!is.finite(log2FoldChange_model)),
           removed=sum(!is.finite(log2FoldChange_requantified)),threshold=sum(threshold_changed),
           changed_sign=sum(effect_changed_sign))])
write_precise(t,file.path(out,"26i_gene_sensitivity.tsv.gz"))
