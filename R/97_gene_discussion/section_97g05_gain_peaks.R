# 97_gene_discussion/section_97g05_gain_peaks.R
# Does the adult 5hmCG response differ inside ubiquitin gains and elsewhere?
# Slide 7 and HTML 13. Unit is a disjoint region by gene, age and pool.
# Inputs are the 38l1 direct integer-count summaries and 38a libraries.
# Outputs under 97_gene_discussion/tables are peak_genes.tsv.gz,
# peak_effects.tsv, peak_age.tsv and peak_components.tsv.
# Working directory is research/R
# Rscript 97_gene_discussion/section_97g05_gain_peaks.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("38_gene_contacts/scale_models.R")
setDTthreads(1L)
tables <- "97_gene_discussion/tables"
arm_values <- readRDS("38_gene_contacts/tables/direct_regions.rds")
libraries <- fread("38_gene_contacts/tables/libraries.tsv")

# 1. Use all common CpGs in eligible adult gain peaks overlapping a
# nonoverlapping coding gene and the other covered CpGs of that gene.
# The local notation here uses offsets 0:7 for adults, PH0:PH7 for P12.
# Retain genes with a zero typed sum until a share is needed.
observed <- arm_values[test=="all" & fold=="all"]
inside <- observed[arm=="inside"][order(gene)]
rest <- observed[arm=="rest"][order(gene)]
stopifnot(identical(inside$gene_id,rest$gene_id),!anyDuplicated(inside$gene),
          min(inside$sites,rest$sites)>=10)
values <- function(x,field) as.matrix(x[,paste0(field,0:7),with=FALSE])
typed <- function(x) values(x,"M")+values(x,"H")
members <- inside[,.(gene,gene_id,chrom,inside_sites=sites)]
members[,rest_sites:=rest$sites]
members[,inside_positive:=rowSums(typed(inside)<=0)==0]
members[,rest_positive:=rowSums(typed(rest)<=0)==0]
members[,defined:=inside_positive & rest_positive]
print(members[, .N,by=.(inside_positive,rest_positive)])
print(head(members[defined==FALSE]))
write_precise(members,file.path(tables,"peak_genes.tsv.gz"))

# 2. Match the original adult sex and batch pairs. At P12 the historical
# interval paired suffixes within sex. Keep the alternative sex-adjusted
# model separate, since control and mutant pups are different animals.
change <- function(z) z[,5:8,drop=FALSE]-z[,1:4,drop=FALSE]
arms <- list(inside=inside,rest=rest)
levels <- lapply(arms,function(x) list(P12=values(x,"PH"),adult=values(x,"H"),total=values(x,"T")))
levels$difference <- Map("-",levels$inside,levels$rest)
summaries <- list()
for(arm in names(levels)) for(measure in names(levels[[arm]])) {
  x <- levels[[arm]][[measure]]
  pairs <- colMeans(change(x))
  effect <- rowMeans(change(x))
  omissions <- vapply(paste0("chr",1:19),function(chr) mean(effect[members$chrom!=chr]),0)
  bounds <- genomic_interval(c(mean(effect),omissions))
  summaries[[length(summaries)+1]] <- data.table(arm,measure,genes=nrow(x),
       control=mean(x[,1:4]),mutant=mean(x[,5:8]),points=bounds[1],ge_lo=bounds[2],ge_hi=bounds[3],
       F1=pairs[1],F2=pairs[2],M1=pairs[3],M2=pairs[4])
}
effects <- rbindlist(summaries)
print(effects[,.(arm,measure,genes,control,mutant,points)])
write_precise(effects,file.path(tables,"peak_effects.tsv"))

# 3. Compare the change from P12 to adult in each region. For the gap,
# subtract the regions in each pool before calculating either age effect.
# The two independent age variances use Welch degrees of freedom.
compare_ages <- function(x) {
  early <- colMeans(x$P12)
  late <- colMeans(change(x$adult))
  paired <- early[5:8]-early[1:4]
  p12 <- copy(libraries[stage=="P12"])
  p12[,H:=early]
  fit <- lm(H~sex+condition,data=p12)
  label <- "conditionmutant"
  alternatives <- data.table(method=c("suffix_pairs","sex_adjusted"),
        young=c(mean(paired),coef(fit)[[label]]),
        variance=c(var(paired)/4,vcov(fit)[label,label]),df=c(3,df.residual(fit)))
  old_variance <- var(late)/4
  alternatives[,adult:=mean(late)]
  alternatives[,change:=adult-young]
  alternatives[,welch:=(variance+old_variance)^2/(variance^2/df+old_variance^2/3)]
  alternatives[,half:=qt(.975,welch)*sqrt(variance+old_variance)]
  alternatives[,.(method,young,adult,change,welch,lo=change-half,hi=change+half)]
}
age <- rbindlist(lapply(levels,compare_ages),idcol="arm")
print(age)
write_precise(age,file.path(tables,"peak_age.tsv"))

# 4. The f share is defined only if M+H is positive for both regions
# in all eight adult pools. Compute the exact decomposition for each
# gene and pair before reducing to means.
components <- function(x) {
  selected <- x[which(members$defined)]
  H <- values(selected,"H")
  S <- typed(selected)
  f <- H/S
  amount <- change(S)*(f[,1:4]+f[,5:8])/2
  composition <- change(f)*(S[,1:4]+S[,5:8])/2
  stopifnot(max(abs(change(H)-amount-composition))<1e-10)
  data.table(genes=nrow(selected),H=mean(change(H)),F=100*mean(change(f)),
             H_amount=mean(amount),H_composition=mean(composition))
}
parts <- rbindlist(lapply(arms,components),idcol="arm")
print(parts)
write_precise(parts,file.path(tables,"peak_components.tsv"))
cat("Saved the full and typed populations and both age comparisons in",tables,"\n")
