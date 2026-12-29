# 29_residue/section_29re24_three_mark_figure_data.R
# Which denominators, scores and intervals support the four figure panels?
# Unit    a first-assignment gene status, an RNA library or an estimated change in a gene group
# Inputs  29re08, 29re10, 29re12, 29re13 and 29re17
# Outputs 29_residue/tables/ residue_plot_combinations, samples, locations, increment and display coordinates
# From research/R in mariner_env run
# Rscript 29_residue/section_29re24_three_mark_figure_data.R

library(data.table)
setDTthreads(1L)
source("29_residue/rna_arms.R")
out <- residue_root
prefix <- file.path(out,"residue_plot_")
d <- selected_gene("initial")
status <- fread(file.path(out,"residue_rotation_combinations.tsv"))
codes <- fread(file.path(out,"residue_rotation_codes.tsv.gz"))
measured <- fread(file.path(out,"residue_genes_initial_rna_libraries.tsv.gz"))
reported <- fread(file.path(out,"residue_genes_initial_rna.tsv"))
checks <- fread(file.path(out,"residue_gene_check_initial_effects.tsv"))
increment <- fread(file.path(out,"residue_increment_effects.tsv"))

# 29re24.1  Panel A, each combination of three confirmed criteria ----
# The intervals resample chromosomes, preserving the covariance
# of numerator and denominator. The top row is compared with
# all seven remaining rows together in panel B.
display_order <- c(7L,6L,5L,3L,4L,2L,1L,0L)
stopifnot(identical(d$id10,codes$id10))
draws <- chromosome_draws(d$chrom)
rates <- rbindlist(lapply(display_order,function(pattern) {
  selected <- codes$code_0==pattern
  down <- selected & d$adult_genotype_down
  check <- status[code==pattern]
  stopifnot(check$n==sum(selected),check$RNA_down==sum(down))
  tally <- chromosome_totals(1*cbind(down,selected),d$chrom,draws)
  stopifnot(min(tally[,2L])>0)
  bounds <- probability_limits(tally[,1L]/tally[,2L])
  data.table(code=pattern,down=sum(down),n=sum(selected),rate=sum(down)/sum(selected),
             chr_low=bounds[1L],chr_high=bounds[2L])
}))
print(rates)
write_precise(rates,paste0(prefix,"combinations.tsv"))
rates[,y:=8L-.I]
symbols <- rbindlist(lapply(1:3,function(j)rates[,.(code,y,mark=c("K27me1","K36me3","K36me2")[j],
      x=c(-.48,-.28,-.08)[j],active=bitwAnd(code,c(4L,2L,1L)[j])>0L)]))
write_precise(symbols,paste0(prefix,"symbols.tsv"))

# 29re24.2  Panel B, each library with the adjusted group difference ----
# Within each age put control and mutant means half a fitted
# genotype coefficient on either side of the observed grand mean.
show <- function(z)z[population=="all" & selection=="confirmed" & reference=="others" &
                method=="matched" & library_set=="held" & arm=="difference"]
x <- show(measured)
prior <- show(reported)
value <- age_by_library(x,x$score)
stopifnot(nrow(x)==18L,max(abs(value$estimate-prior$estimate[match(gene_ages,prior$age)]))<1e-8)
scores <- list()
for (i in 1:2) {
  age <- c("p12","adult")[i]
  y <- x[stage==age]
  for (j in 1:2) {
    gt <- c("ctrl","mut")[j]
    v <- y[condition==gt][order(public_name)]
    stopifnot(nrow(v)==c(5L,4L)[i])
    offset <- 2.7*(i-1L)+j-1L
    v[,x:=offset+seq(-.19,.19,length.out=.N)]
    v[,adjusted_mean:=mean(y$score)+(j-1.5)*value$estimate[i]]
    scores[[length(scores)+1L]] <- v
  }
}
samples <- rbindlist(scores)
write_precise(samples,paste0(prefix,"samples.tsv"))

# 29re24.3  Panel C uses the 701 positional genes, D the pooled two-mark reference ----
# C and D display fitted arm effects, not the difference of
# their estimates. Keep the t intervals over libraries.
positions <- checks[population=="located" & method=="matched" & assay=="adult" &
      group %in% c("higher","comparison") & location %in% c("local","tss","interior")]
positions[,category:=location]
additional <- increment[criterion=="K36me2" & method=="plus" & library_set=="held" &
                         arm %in% c("higher","comparison")]
additional[,c("category","group"):=list(age,arm)]
stopifnot(nrow(positions)==6L,nrow(additional)==6L)
write_precise(positions,paste0(prefix,"locations.tsv"))
write_precise(additional,paste0(prefix,"increment.tsv"))
cat("Saved eight rates, 18 libraries, two sets of six estimates and all criteria in",out,"\n")
