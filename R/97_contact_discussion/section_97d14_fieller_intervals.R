# 97_contact_discussion/section_97d14_fieller_intervals.R
# How much does gain-minus-loss separation change with age in each genotype?
# Earlier HTML talk and summary. Unit is a control or mutant age contrast.
# Input is the 97d13 library-level separation at the same matched pairs.
# Outputs under 97_contact_discussion/tables/early are cohorts.tsv,
# fieller.tsv and figure_values.tsv.
# Working directory is research/R
# Rscript 97_contact_discussion/section_97d14_fieller_intervals.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/measurement_tables.R")
setDTthreads(1L)
tables <- "97_contact_discussion/tables/early"
measurements <- fread(file.path(tables,"samples.tsv"))
shown <- c("pc","u10_near","hmc","mc")
units <- c("PC1 units","log2 contact ratio","percentage points","percentage points")
labels <- c("Hi-C compartment PC1","Long vs. nearer contacts","5hmCG","5mCG")
confidence <- .975

# 1. The original calculation reread separations printed to eleven
# significant digits. Carry the unrounded measurements alongside that
# version to isolate the numerical consequence of this handoff.
full <- measurements[,.(assay,age,genotype,track,diff)]
saved <- after_export(full)
samples <- rbindlist(list(reported=saved,unrounded=full),idcol="version")
groups <- samples[,.(n=.N,separation=mean(diff),variance=var(diff)/.N),
                  by=.(version,assay,age,genotype)]
print(groups[assay=="mc" & version=="reported"])
write_precise(groups,file.path(tables,"cohorts.tsv"))

# 2. For each genotype subtract the earlier mean from the adult mean.
# Treat the four groups as independent for these intervals. The minimum
# group size minus one supplies the degrees of freedom. Region pairs
# improve genomic matching but do not increase the library count.
age_change <- function(x) {
  younger <- x[age!="adult"]
  later <- x[age=="adult"]
  stopifnot(nrow(younger)==1L,nrow(later)==1L)
  c(change=later$separation-younger$separation,variance=later$variance+younger$variance)
}
example <- groups[assay=="mc" & version=="reported"]
print(age_change(example[genotype=="control"]))
print(age_change(example[genotype=="mutant"]))

# 3. For a candidate ratio r invert the two-sided t test
# (mutant - r*control)^2 <= t^2 * (variance_mutant + r^2*variance_control).
# If the quadratic opens down or has no distinct real roots, retain
# missing bounds and flag the absence of a finite interval.
fieller <- function(x) {
  control <- age_change(x[genotype=="control"])
  mutant <- age_change(x[genotype=="mutant"])
  denominator <- control[["change"]]
  numerator <- mutant[["change"]]
  df <- min(x$n)-1L
  t_value <- qt(1-(1-confidence)/2,df)
  A <- denominator^2 - t_value^2 * control[["variance"]]
  B <- -2*denominator*numerator
  C <- numerator^2 - t_value^2 * mutant[["variance"]]
  discriminant <- B^2 - 4*A*C
  bounded <- A>0 & discriminant>0
  roots <- if (bounded) (-B+c(-1,1)*sqrt(discriminant))/(2*A) else c(NA_real_,NA_real_)
  data.table(age_c=denominator,age_m=numerator,ratio=numerator/denominator,
             confidence,df,t_value,A,B,C,discriminant,bounded,lib_lo=roots[1],lib_hi=roots[2])
}
results <- groups[,fieller(.SD),by=.(version,assay)]
print(results[version=="reported",.(assay,age_c,age_m,ratio,lib_lo,lib_hi)])
write_precise(results,file.path(tables,"fieller.tsv"))

# 4. Restore the four displayed rows, including signed control and
# mutant changes. Two negative 5mCG effects can give a positive ratio.
# The 97.5% limits allow a conservative comparison of two endpoints.
# They are individual intervals here, with no adjustment across all rows.
figure <- results[version=="reported"][match(shown,assay)]
stopifnot(all(figure$bounded),all(figure$assay==shown))
figure[,label:=labels]
figure[,unit:=units]
figure[,contains_one:=lib_lo<=1 & lib_hi>=1]
figure[,control_text:=sprintf("%+.3f",age_c)]
figure[,mutant_text:=sprintf("%+.3f",age_m)]
figure[,ratio_text:=sprintf("%.2f",ratio)]
figure[,interval_text:=sprintf("%.3f to %.3f",lib_lo,lib_hi)]
print(figure[,.(label,unit,control_text,mutant_text,ratio_text,interval_text)])
write_precise(figure,file.path(tables,"figure_values.tsv"))
cat("Saved sample means and Fieller limits for both numerical paths in",tables,"\n")
