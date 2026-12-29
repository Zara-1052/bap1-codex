# 29_normal_reference/section_29no06_age_and_genotype.R
# Where do normal age and mutant effects point in opposite directions?
# Unit    one active gain summit, a coding gene or an expressed gene's internal block, weighted within population
# Inputs  29no05 counts and library identities
# Outputs 29_normal_reference/tables/ normal_course_sites.tsv.gz, population rosters and three transformations per sample
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no06_age_and_genotype.R

library(data.table)
setDTthreads(1L)
source("29_normal_reference/age_measurements.R")
out <- normal_root
raw <- normal_counts("long")
genes <- raw$d

# 29no06.1  Choose populations before ranking the measurements ----
# The expressed flag uses the Bap1 nuclear RNA fit and the 100
# base-mean cutoff. Separate that selection from a length filter
# alone. The 4,752 gain sites already require a mutant ub increase.
print(genes[,.(n=.N),by=.(expressed,long=gene_bp>=100000L)])
eligible <- lapply(normal_groups[1:5],function(name)use_regions(genes,name))
names(eligible) <- normal_groups[1:5]
print(vapply(eligible,sum,0))
stopifnot(sum(eligible$long)==1471L)
write_precise(cbind(genes[,.(id,name,chrom,gene_bp,retained_bp,baseMean)],as.data.table(eligible)),
              file.path(out,"gene_eligibility.tsv.gz"))
blocks <- normal_counts("interior")$d
block_status <- blocks[,.(id,name,block,chrom,ordinal,bp,expressed,internal)]
block_status[,n_interior:=sum(internal),by=id]
block_status[,included:=use_regions(blocks,"interior")]
write_precise(block_status,file.path(out,"block_eligibility.tsv.gz"))

# 29no06.2  Follow one gene's four normal and eight Bap1 libraries ----
# For each gene compare P94 minus P12 in external males with
# mutant minus control in the adult experiment. These are
# relative log2 densities from separate sets of animals.
example <- age_panel(raw,"long","density")
pick <- match("Lsamp",example$d$name)
if (is.na(pick)) pick <- 1L
print(example$d[pick,.(id,name,chrom,start,end,gene_bp,retained_bp)])
for (mark in c("normal","me1")) {
  j <- match(example$d$id[pick],raw$d$id)
  panel <- example$meta[[mark]][,.(key,age,condition,sex,collection)]
  print(cbind(panel,fragments=raw$count[[mark]][j,],per_kb_million=raw$rate[[mark]][j,],
              log2_density=example$x[[mark]][pick,]))
}
change <- group_change(example$x$normal)
effect <- group_change(example$x$me1)
print(head(cbind(example$d[,.(name,id)],P94_minus_P12=change,mut_minus_ctrl=effect)))
cat("Long genes, Pearson correlation of normal and Bap1 changes",cor(change,effect),"\n")

# 29no06.3  Retain both offset conventions and the scale-free comparison ----
# The density transform takes the log after adding an offset
# to the *rate*. The half-fragment transform adds 0.5 to the
# *count*. A third analysis ranks the raw density within sample.
# For interior blocks remove the gene mean after transformation,
# giving all retained blocks of each gene one vote in total.
tables <- populations <- list()
for (group in normal_groups) {
  if (group %in% c("interior","sites")) raw <- normal_counts(group)
  transformed <- list()
  for (scale in normal_scales) {
    panel <- age_panel(raw,group,scale)
    transformed[[scale]] <- panel$x
  }
  d <- panel$d
  w <- panel$w
  id <- switch(group,sites=c("landmark","chrom","center"),interior=c("id","chrom","block"),c("id","chrom"))
  z <- cbind(d[,..id],population=group,weight=w)
  for (mark in assays) {
    y <- transformed$density[[mark]]
    z[,(paste0("change_",mark)):=group_change(y)]
    z[,(paste0("initial_",mark)):=rowMeans(y[,seq_len(ncol(y)%/%2L)])]
  }
  if (group=="interior") {
    stopifnot(max(abs(z[,sum(weight),by=id]$V1-1/uniqueN(d$id)))<1e-12,
        max(abs(z[,mean(change_me1),by=id]$V1))<1e-10)
  }
  tables[[group]] <- z
  populations[[group]] <- list(group=group,records=d[,..id],w=w,levels=transformed)
  cat(group,nrow(d),"rows and",if (group=="sites") nrow(d) else uniqueN(d$id),"units\n")
}
write_precise(rbindlist(tables,fill=TRUE),file.path(out,"normal_course_sites.tsv.gz"))
saveRDS(populations,file.path(out,"population_profiles.rds"))
cat("Saved all three scales in",out,"\n")
