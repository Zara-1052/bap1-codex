# 29_normal_reference/section_29no15_reference_pairs.R
# Does one shallow normal library determine the apparent opposition between development and genotype?
# Unit    one choice of one or both P12 and P94 libraries, each evaluated in three populations
# Inputs  29no14 summit counts, 29c12–14 coding counts, 29no05 library names and 29no08 original projections
# Outputs 29_normal_reference/tables/ normal_reference_pairs.tsv, sample-specific slopes and pair definitions
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no15_reference_pairs.R

library(data.table)
setDTthreads(1L)
source("29_coding/block_measurements.R")
out <- "29_normal_reference/tables"
key <- fread(file.path(out,"normal_course_sources.tsv"))[mark %in% c("normal","me1")]
genes <- fread(file.path(study_tables,"coding_methyl_forms.tsv.gz"))
sites <- fread(file.path(out,"normal_site_counts.tsv.gz"))
full <- fread(file.path(out,"normal_course_effects.tsv"),dec=".")[
                   assignment=="ordered" & method=="observed" & mode=="density"]
stopifnot(identical(key$age,rep(c("P12","P94","P63","P78","P63","P78"),each=2L)),
     identical(key$condition,rep(c("P12","P94","ctrl","mut"),times=c(2,2,4,4))))
print(key[,.(key,condition,age,map30)])

# 29no15.1  Assemble the density estimates afresh ----
# Replacing one reference must leave the Bap1 outcome
# libraries and all retained-gene widths unchanged.
gene_counts <- lapply(c("normal","me1"),function(label) {
  q <- fread(file.path(study_tables,paste0("coding_",label,"_counts.tsv.gz")))[
                    scope=="coding" & mode=="map30"]
  stopifnot(!anyDuplicated(q$id))
  x <- q[match(genes$id,id)]
  stopifnot(identical(x$id,genes$id),all(x$bp==genes$retained_bp))
  as.matrix(x[,key[mark==label,key],with=FALSE])
})
n <- do.call(cbind,gene_counts)
stopifnot(identical(colnames(n),key$key))
gene_signal <- historical_log(sweep(n*1e9/genes$retained_bp,2L,key$map30,"/")+.025)
site_signal <- historical_log(sweep(as.matrix(sites[,key$key,with=FALSE])*1e6,2L,key$map30,"/")+.25)
panels <- list(all=gene_signal,long=gene_signal[genes$expressed & genes$gene_bp>=100000L,],sites=site_signal)
stopifnot(identical(unname(vapply(panels,nrow,0L)),c(17936L,1471L,4752L)))

# 29no15.2  Repeat all nine choices of normal libraries ----
# The age predictor changes. So does the P94 covariate when
# a late library is omitted. In each case compare mutant minus
# control on the sample-specific slopes, with separate P63 and
# P78 readouts and a check against regression on the mean effect.
choices <- list("1"=1L,"2"=2L,both=1:2)
plans <- CJ(p12=names(choices),p94=names(choices),sorted=FALSE)
plans[,p12_ids:=vapply(p12,function(i)paste(key$key[choices[[i]]],collapse=","),"")]
plans[,p94_ids:=vapply(p94,function(i)paste(key$key[2L+choices[[i]]],collapse=","),"")]
print(plans)
results <- samples <- list()
for (group in names(panels)) {
  y <- panels[[group]]
  Bap1 <- y[,5:12]
  genotype <- group_change(Bap1)
  reference <- rowMeans(y[,3:4])-rowMeans(y[,1:2])
  for (i in seq_len(nrow(plans))) {
    a <- plans$p12[i]
    b <- plans$p94[i]
    early <- rowMeans(y[,choices[[a]],drop=FALSE])
    late <- rowMeans(y[,2L+choices[[b]],drop=FALSE])
    change <- late-early
    for (field in c("age","age_at_fixed_adult")) {
      design <- cbind(intercept=1,change)
      if (field=="age_at_fixed_adult") design <- cbind(design,late)
      beta <- lm.fit(design,Bap1)$coefficients[2L,]
      differences <- beta[5:8]-beta[1:4]
      slope <- unname(lm.fit(design,genotype)$coefficients[2L])
      stopifnot(abs(slope-mean(differences))<1e-10)
      if (a=="both" && b=="both") {
        expected <- full[population==group & term==field,estimate]
        stopifnot(length(expected)==1L,abs(expected-slope)<1e-10)
      }
      id <- data.table(group,n=nrow(y),p12=a,p94=b,term=field)
      results[[length(results)+1L]] <- cbind(id,rho_vs_both=cor(change,reference,method="spearman"),
               normal_pearson=cor(change,reference),estimate=slope,
               P63=mean(differences[1:2]),P78=mean(differences[3:4]))
      samples[[length(samples)+1L]] <- cbind(id,sample=colnames(Bap1),slope=as.numeric(beta))
    }
  }
}
table <- rbindlist(results)
stopifnot(nrow(table)==54L)
print(table[group %in% c("long","sites") & term=="age"])
write_precise(table,file.path(out,"normal_reference_pairs.tsv"))
write_precise(plans,file.path(out,"reference_pair_ids.tsv"))
write_precise(rbindlist(samples),file.path(out,"reference_pair_slopes.tsv"))
cat("Saved",nrow(table),"age comparisons in",out,"\n")
