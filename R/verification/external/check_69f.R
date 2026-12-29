# Rscript verification/external/check_69f.R
# Compare every emitted bit on the available probe. The chromosome
# event files do not store the spot ID, so a matching prefix cannot
# establish the absence of an unrecorded event after its last match.
source("69_strand_index/paired_placements.R")
source("shared/precision.R")
file <- "69_strand_index/tables/probe_calls.tsv"
ref <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/sequence/em_genome")
z <- read.delim(file)
results <- list()
for (run in unique(z$run)) {
  for (j in 1:19) {
    x <- z[z$run==run & z$chr==j, ]
    chr <- paste0("chr",j)
    expected <- readBin(file.path(ref,run,paste0(chr,".ev")),"raw",n=8L*nrow(x))
    actual <- event_bytes(x)
    stopifnot(length(expected)==length(actual))
    bad <- which(expected!=actual)
    if (length(bad)) print(x[(bad[1]-1L)%/%8L+1L, ])
    results[[paste(run,chr)]] <- data.frame(run,chr,observations=nrow(x),paired=sum(x$insert>0),
                    R1=sum(x$mate==1),R2=sum(x$mate==2),bytes=length(actual),failed=length(bad))
  }
}
checks <- do.call(rbind,results)
write_precise(checks,"verification/external/69f.tsv")
print(colSums(checks[-(1:2)]))
stopifnot(sum(checks$failed)==0L,sum(checks$observations)==nrow(z))
