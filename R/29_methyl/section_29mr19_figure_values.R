# 29_methyl/section_29mr19_figure_values.R
# Which within-library comparisons give the figure its four plotted responses?
# Unit    a pooled group effect, mean over two conditional differences or individual RNA score
# Inputs  29mr04 fitted results and individual arm scores, 29mr06 RNA score and age interaction
# Outputs 29_methyl/tables/ four-panel values, intervals, labels and raw plotted libraries
# From research/R in mariner_env run
# Rscript 29_methyl/section_29mr19_figure_values.R

library(data.table)
setDTthreads(1L)
source("29_methyl/outcomes.R")
out <- methyl_root
discordant <- "lowM_highK_minus_highM_lowK"
measures <- list(main=c("adult","rna_25kb"),genes=c("adult","rna_25kb","gene_RNA"))
groups <- contrasts <- list()

# 29mr19.1  Start from the four individual weighted levels ----
# For the two site panels each arm compares four control
# libraries with four mutants. The gene model uses an
# independently balanced set of one summit per expressed gene.
for (population in names(measures)) {
  prefix <- file.path(out,paste0("methyl_disjoint_",population,"_"))
  scores <- fread(paste0(prefix,"effects.tsv"),dec=".")[mode!="unique" & scale=="meanlog"]
  samples <- fread(paste0(prefix,"samples.tsv.gz"),dec=".")[mode!="unique" & scale=="meanlog"]
  stopifnot(all(scores$assignments==288L),all(scores$split== -1L))
  for (measurement in measures[[population]]) {
    x <- scores[outcome==measurement]
    y <- samples[outcome==measurement]
    independently <- y[,.(effect=mean(log_level[condition=="mut"])-mean(log_level[condition=="ctrl"]),
                           sampled=.N),by=contrast][match(four_arms,contrast)]
    levels <- x[match(four_arms,contrast)]
    averages <- x[match(c("M_average","K_average"),contrast)]
    derived <- as.vector(four_comparisons[averages$contrast,]%*%levels$estimate)
    stopifnot(all(independently$sampled==8L),max(abs(levels$estimate-independently$effect))<1e-8,
          max(abs(averages$estimate-derived))<1e-8)
    print(cbind(data.table(population,measurement,group=four_arms),independently))
    if (population=="main") groups[[measurement]] <- data.table(measurement,group=four_arms,
       x=rep(0:1,2L),me1=rep(c("Lower","Higher"),each=2L),estimate=levels$estimate,
       label=sprintf("%+.3f",levels$estimate))
    if (population=="main" || measurement=="gene_RNA")
      contrasts[[measurement]] <- averages[,.(measurement,contrast,estimate,lower=low,upper=high,
                                    genomic_low=chr_low,genomic_high=chr_high)]
  }
}
write_precise(rbindlist(groups),file.path(out,"methyl_plot_groups.tsv"))
write_precise(rbindlist(contrasts),file.path(out,"methyl_plot_contrasts.tsv"))

# 29mr19.2  Plot actual RNA library scores at the two ages ----
# Use the early and held adult libraries only. Horizontal
# offsets keep the samples distinguishable and introduce no
# randomness. The labels use the age-specific fitted effects.
samples <- fread(file.path(out,"methyl_gene_age_libraries.tsv.gz"),dec=".",
             colClasses=list(character=c("birth_date","collection_date")))
d <- samples[contrast==discordant & comparison=="held_adult"]
stopifnot(nrow(d)==18L,!anyDuplicated(d$public_name))
write_precise(d,file.path(out,"methyl_plot_gene_libraries.tsv"))
setorder(d,stage,condition,public_name)
d[,at:=as.integer(stage=="adult")+ifelse(condition=="ctrl",-.15,.15)]
d[,x:=at+seq(-.073,.073,length.out=.N),by=.(stage,condition)]
d[,average:=mean(observed),by=.(stage,condition)]
age <- fread(file.path(out,"methyl_gene_age.tsv"),dec=".")[contrast==discordant & subset=="held_adult"]
age[,x:=match(age,c("P11_P12","adult"))-1L]
age[,label:=ifelse(is.na(x),sprintf("Age difference %+.3f  [%+.3f, %+.3f]",estimate,individual_low,individual_high),
                      sprintf("Δ %+.3f",estimate))]
print(age[,.(age,label)])
write_precise(d,file.path(out,"methyl_plot_positions.tsv"))
write_precise(age,file.path(out,"methyl_plot_age.tsv"))
cat("Saved four panels and label positions in",out,"\n")
