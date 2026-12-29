# Rscript verification/core/check_precision.R
# Real contact bytes and very small doubles, plus integer boundaries
# above double precision, negative integers, zero and a missing value.
source("shared/precision.R")
record <- data.table::fread("verification/contacts/33_size_only_integer64_initial.tsv",
                          colClasses="character",data.table=FALSE)
real <- head(record$now_bytes,6)
labels <- c(real,"0","-8","9007199254740993","9223372036854775807",NA_character_)
x <- data.frame(bytes=bit64::as.integer64(labels),p=as.numeric(record$bytes[seq_along(labels)]))
x$p[1:3] <- c(1e-311,2^-1074,NA_real_)
dest <- "verification/core/precision.tsv"
write_precise(x,dest)
saved <- read.delim(dest,colClasses="character",na.strings="NA")
stopifnot(identical(saved$bytes,labels),identical(as.numeric(saved$p),x$p))
print(saved)
