# 64_atac/section_64s4_concentrations.R
# How much of the concentration offset can the mean size convention explain?
# Unit    A tested autosomal interval with a finite mean in both genotypes.
# Inputs  64g depths, 64h calibration, 64h2 animal-level offsets and FRiP.
# Outputs 64_atac/tables/{concentrations,rounded_animal_means,date_shifts}.tsv.
# From research/R run   Rscript 64_atac/section_64s4_concentrations.R

source("shared/precision.R")
folder <- "64_atac/tables"
depth <- read.delim(file.path(folder,"libsizes.tsv"))
models <- "64_atac/models"
data.table::setDTthreads(1L)

# 1. Dividing a size by the arithmetic mean instead of the
# geometric mean multiplies every normalized count by AM/GM.
# A read count of exactly twice the fragment count would add
# a further one on this log2 concentration scale.
sizes <- depth$reads_q15_all/2
shift <- log2(mean(sizes)/exp(mean(log(sizes))))
calibration <- list()
for (region in c("fullpeak","summit","bed_full")) {
  d <- read.delim(file.path(models,region,"calibration.tsv.gz"))
  ok <- is.finite(d$my_conc_ctrl) & is.finite(d$my_conc_mut)
  x <- d[ok,]
  difference <- with(x,my_conc_mut-my_conc_ctrl)
  target <- with(x,lab_conc_mut-lab_conc_ctrl)
  ctrl <- median(x$my_conc_ctrl-x$lab_conc_ctrl)
  mutant <- median(x$my_conc_mut-x$lab_conc_mut)
  calibration[[region]] <- data.frame(region,tested=nrow(d),finite=nrow(x),shift,
    r_ctrl=cor(x$my_conc_ctrl,x$lab_conc_ctrl),r_mut=cor(x$my_conc_mut,x$lab_conc_mut),
    r_difference=cor(difference,target),r_model=cor(d$my_lfc_full,d$lab_fold,use="complete.obs"),
    ctrl,mutant,ctrl_arithmetic=ctrl+shift,mutant_arithmetic=mutant+shift,
    ctrl_arithmetic_twice=ctrl+shift+1,mutant_arithmetic_twice=mutant+shift+1)
}
results <- do.call(rbind,calibration)
print(results)
write_precise(results,file.path(folder,"concentrations.tsv"))

# 2. The audit printed means after rounding every animal to
# four decimal places. The corresponding unrounded means are
# in 64h2 by_date.tsv. Quantify both collection shifts.
means <- changes <- list()
for (region in c("fullpeak","bed_full")) {
  input <- file.path(models,region)
  a <- read.delim(file.path(input,"per_library_offsets.tsv"))
  b <- read.delim(file.path(input,"frip.tsv"))
  stopifnot(identical(a$library,b$library),all(a$date==b$date))
  values <- data.frame(a[c("offset_full_library","offset_RLE")],
                       b[c("FRiP_autosomal","FRiP_vs_bam","chrM_share_q15")])
  printed <- aggregate(round(values,4L),b[c("date","genotype")],mean)
  means[[region]] <- data.frame(region,printed)
  original <- read.delim(file.path(input,"by_date.tsv"))
  for (version in c("full","rounded")) {
    d <- if (version=="full") original else printed
    control <- d[d$genotype=="ctrl",]
    mutant <- d[d$genotype=="mut",]
    stopifnot(identical(control$date,mutant$date))
    delta <- mutant[names(values)]-control[names(values)]
    changes[[paste(region,version)]] <- data.frame(region,version,date=control$date,delta)
  }
}
print(do.call(rbind,changes))
write_precise(do.call(rbind,means),file.path(folder,"rounded_animal_means.tsv"))
write_precise(do.call(rbind,changes),file.path(folder,"date_shifts.tsv"))
cat("Saved calibration, transformed offsets and date contrasts in",folder,"\n")
