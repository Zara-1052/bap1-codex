# 29_sides/section_29s28_redistribution_data.R
# How do the pooled and fixed-weight effects compare across flanks and internal gene blocks?
# Unit    one signed contribution, fixed-weight effect or individual H3K27me3 library
# Inputs  29s25–27 and 29c23 results for all eligible loci
# Outputs 29_sides/tables/ redistribution_plot tables and both original and revised display coordinates
# From research/R in mariner_env run
# Rscript 29_sides/section_29s28_redistribution_data.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_sides/tables"
regions <- c("inner","near","outer","gene")
group_size <- c(3330L,3068L,2418L,1451L)
sides <- fread(file.path(out,"side_contribution_effects.tsv"))[scope=="complete" & region==where]
genes <- fread("29_coding/tables/within_contribution_initial_summary.tsv")[match=="sequence" & subset=="all"]
setnames(genes,c("outcome","genes"),c("age","loci"))
genes[,region:="gene"]
within <- fread(file.path(out,"side_contribution_fixed.tsv"))[scope=="complete" & region==where]
gene_fixed <- fread(file.path(out,"within_contribution_fixed.tsv"))
side_library <- fread(file.path(out,"side_redistribution_samples.tsv.gz"))[
                          scope=="complete" & other=="none" & zero=="half"]
gene_library <- fread(file.path(out,"gene_high_side_samples.tsv"))

# 29s28.1  Recover both contributions to each pooled contrast ----
# Empty observations carry their counterpart's fraction in the
# decomposition. A fixed half replaces an unmeasured fraction only
# in the separate comparison of genomic shares.
columns <- c("region","age","metric","loci","estimate","chr_lo","chr_hi","any_zero","zero")
parts <- rbind(sides[,..columns],genes[,..columns])[
    zero=="carry" & metric %in% c("within","amount","total")]
contributions <- dcast(parts,region+age~metric,value.var="estimate")
stopifnot(nrow(contributions)==12L,nrow(parts)==36L,
      all(abs(contributions$within+contributions$amount-contributions$total)<1e-10))
print(contributions[age=="adult_minus_early"])
fixed <- rbind(within[,!c("scope","where")],gene_fixed[,region:="gene"],use.names=TRUE)[method=="half"]
stopifnot(nrow(fixed)==12L,all(fixed[age=="early"][match(regions,region),n]==group_size))

# 29s28.2  Reconstruct all sixteen library shares in each region ----
# The two groups of four at each age imply 64 points. Confirm that
# their raw mean differences also equal the adjusted coefficients.
columns <- c("sample","collection","condition","measure","age","region","n")
libraries <- rbind(side_library[,..columns],gene_library[,..columns])
stopifnot(nrow(libraries)==64L,all(libraries[,uniqueN(region),by=sample]$V1==4L))
means <- libraries[,.(value=mean(measure),size=.N),by=.(region,age,condition)]
wide <- dcast(means,region+age~condition,value.var="value")
agreement <- merge(wide,fixed,by=c("region","age"))
stopifnot(all(means$size==4L),nrow(agreement)==8L,all(abs(agreement$ctrl-agreement$first)<1e-9),
   all(abs(agreement$mut-agreement$second)<1e-9),all(abs(agreement$mut-agreement$ctrl-agreement$estimate)<1e-9))
write_precise(parts,file.path(out,"redistribution_plot_parts.tsv"))
write_precise(fixed,file.path(out,"redistribution_plot_fixed.tsv"))
write_precise(libraries,file.path(out,"redistribution_plot_samples.tsv"))

# 29s28.3  Retain the original and revised offsets and label sizes ----
# Jitter here is deterministic. Keep neighboring dots in the
# original library order within each age and genotype group.
points <- copy(libraries)
points[,center:=match(region,regions)-1L+ifelse(age=="early",-.214,.214)+ifelse(condition=="ctrl",-.086,.086)]
points[,c("original_x","x"):=list(center+seq(-.043,.043,length.out=4L),
                          center+seq(-.058,.058,length.out=4L)),by=.(region,age,condition)]
points[,c("original_size","size"):=list(28,23)]
bars <- merge(parts,contributions[,.(region,age,within)],by=c("region","age"))
bars[,y:=4L-match(region,regions)]
bars[,first:=ifelse(metric=="amount",within,0)]
bars[,last:=first+estimate]
bars[,text_size:=ifelse(abs(estimate)<.075,6.5,9.4)]
bars[,original_size:=9.4]
bars[,label:=sprintf("%.2f",estimate)]
stopifnot(all(bars$estimate<0),all(between(points$measure,41.4,52.5)))
write_precise(points,file.path(out,"redistribution_dots.tsv"))
write_precise(bars,file.path(out,"redistribution_bars.tsv"))
cat("Saved",nrow(parts),"signed components,",nrow(fixed),"shares and",nrow(libraries),"libraries in",out,"\n")
