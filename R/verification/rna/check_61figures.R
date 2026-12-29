# From research/R in cleave   Rscript verification/rna/check_61figures.R
source("verification/rna/state_tables.R")
source("61_state_mixture/states.R")
files <- list.files(archived61,pattern="^figure_.*[.]tsv$")
stopifnot(length(files)==11L)
checks <- lapply(files,check61,fitted=TRUE)
age <- read61("figure_age_shuffle.tsv")
expected <- read61("reassigned_summary.tsv",archived61)
expected$y <- 4-match(expected$rule,c("equal","depth","time","time_depth"))+
              ifelse(expected$train=="F",.105,-.105)*1.5
checks$shuffle <- check61("figure_age_shuffle",age,expected,fitted=TRUE)
signal <- as.numeric(read61("figure_opposite_libraries.tsv",archived61)[bulk_names])
obs <- data.frame(sample=bulk_names,ratio=signal,batch=batch,gt=ifelse(mutant,"Mutant","Control"),
                  center=rep(c(-.325,1.675,.325,2.325),each=3L))
obs$x <- obs$center+rep(seq(-.16,.16,length.out=3L),4L)
obs$mean <- rep(colMeans(matrix(signal,3L)),each=3L)
checks$opposite <- check61("figure_opposite_points",read61("figure_opposite_points.tsv"),obs,fitted=TRUE)
write_checks(do.call(rbind,checks),"verification/rna/61figures.tsv")
