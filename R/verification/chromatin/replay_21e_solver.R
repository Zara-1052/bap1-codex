# Rscript verification/chromatin/replay_21e_solver.R from research/R.
# Feed the earlier split regenerated in 21c through the original check
# to see whether stopping differences arise in the numerical optimizer.
source("21_variant/arm_effects.R")
library(data.table)
setDTthreads(1L)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
arm_dir <- Sys.getenv("BAP1_ARM_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_arms"))
data <- read_effects(arm_dir,"lineage",5L,historical=TRUE)
numeric_columns <- setdiff(names(data),c("chrom","band","id","center","reference"))
# Column-major float32 values from 21c are sent without decimal conversion.
folder <- tempfile("separation_")
dir.create(folder)
writeLines(numeric_columns,file.path(folder,"names.txt"))
connection <- file(file.path(folder,"historical.bin"),"wb")
for (column in numeric_columns) writeBin(data[[column]],connection,size=4L,endian="little")
close(connection)
code <- "verification/chromatin/replay_21e_solver.py"
status <- system2(file.path(work,"environments/astra/bin/python"),c("-B",code,shQuote(folder)))
if (status!=0) stop("Archived optimizer replay failed")
