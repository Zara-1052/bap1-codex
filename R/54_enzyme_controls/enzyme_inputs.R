# 54_enzyme_controls/enzyme_inputs.R
source("53_sequence/sequence_preferences.R")
enzyme_root <- "54_enzyme_controls"
enzyme_tables <- file.path(enzyme_root,"tables")
control_work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
source_data <- file.path(control_work,"retained/strand_biology")
study <- "../reviews/strand_biology"
hexamers <- contexts(2L)
rc <- match(reverse_word(hexamers),hexamers)
mcgw <- as.integer(substr(hexamers,2,2) %in% c("A","C") & substr(hexamers,5,5) %in% c("A","T"))
sha <- function(file) digest::digest(file=file,algo="sha256",serialize=FALSE)
read_control <- function(file) read.delim(file.path(enzyme_tables,file),check.names=FALSE)
