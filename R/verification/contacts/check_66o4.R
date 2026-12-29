# Rscript verification/contacts/check_66o4.R
# One row per fixed combination in the original loop order. Require
# identical directions and decisions at absolute prediction error .05.
# Accept 1e-11 absolute plus 5.1e-9 relative for the nine-digit scan,
# 1e-11 absolute for relative forecast errors.
source("verification/contacts/compare.R")
base <- "../investigations/noncg/results"
out <- "66_noncg/tables"
a <- fread(file.path(out,"calibration_hill.tsv.gz"))
b <- fread(file.path(base,"calibration_hill.tsv.gz"))
stopifnot(identical(sign(a$prediction),sign(b$prediction)),identical(a$error < .05,b$error < .05))
x <- fread(file.path(out,"calibration_relative.tsv"))
y <- fread(file.path(base,"calibration_relative.tsv"))
write_comparisons(list(
     check_columns(a,b,"mean density predictions",tolerance = 1e-11,relative = 5.1e-9,
                      exact = c("CAC_weight","exponent","background")),
     check_columns(x,y,"relative loss calibration",c("training","model"),tolerance = 1e-11)
),"66o4.tsv")
