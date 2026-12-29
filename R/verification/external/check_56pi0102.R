# Rscript verification/external/check_56pi0102.R
source("56_pilot/pilot_moments.R")
source("verification/external/direction_checks.R")
header <- read_tsv(file.path(pilot_folder,"pilot_direction.tsv.gz"))
old <- read_tsv(file.path(original_direction,"pilot_direction.tsv.gz"))
keys <- c("chrom","sample","mode","group","screen")
tests <- list(compare_tables(header,old[names(header)],"pilot metadata",keys))
captured <- read_tsv(file.path(direction_checks,"pilot_all/sites.tsv"))
measured <- read_npz(file.path(original_direction,"pilot_direction.npz"))
stopifnot(identical(as.character(measured$features),pilot_features),
          identical(as.character(measured$response),pilot_endpoints),
          identical(as.character(measured$signals),pilot_signals),
          all(header$row==seq_len(nrow(header))-1L))
# Explicit ordering of the arrays matters. Validate every input row
# and the 6 signal-specific counts. Sums in points allow 1e-7 absolute
# plus 1e-11 relative across a full chromosome, before normalization.
receipts <- list()
for (chr in autosomes) {
  data <- pilot_chromosome(chr)
  inputs <- data$sites
  grid <- data.frame(chrom=chr,sample="all",mode="eligible",group="any",screen=0L,size=nrow(inputs),
      sha=direction_hash(inputs$grid-1L,inputs$region-1L,inputs$code,inputs$shift,inputs$agree,inputs$known))
  z <- readRDS(file.path(pilot_products,paste0(chr,".rds")))
  i <- which(old$chrom==chr)
  stopifnot(all(z$labels$index==old$index[i]))
  z$labels$screen <- as.integer(z$labels$screen)
  selected <- data.frame(z$labels[keys],size=lengths(z$rows),sha=vapply(z$rows,function(k)
                      direction_hash(inputs$grid[k]-1L),""))
  receipts[[chr]] <- rbind(grid,selected)
  # Preserve the labels on the order-sensitive reductions. Require
  # exact genomic and assay identities even for the sparse positions.
  for (field in c("matrix","signed")) {
    current <- aperm(z[[field]],c(3,1,2))
    reference <- measured[[field]][i,,,drop=FALSE]
    stopifnot(identical(dim(current),dim(reference)))
    if (field=="signed") stopifnot(all(current[,,1:5]==reference[,,1:5]))
    else stopifnot(all(current[,1,1]==reference[,1,1]))
    tests[[paste(chr,field)]] <- compare_tables(data.frame(x=c(current)),data.frame(x=c(reference)),
                                paste(chr,field),numeric_fields="x",atol=1e-7,rtol=1e-11)
  }
  cat(chr,nrow(inputs),"pilot dyads,",length(z$matrix)+length(z$signed),"product and count entries\n")
}
all <- do.call(rbind,receipts)
stopifnot(!anyDuplicated(all[keys]),!anyDuplicated(captured[keys]))
tests$members <- compare_tables(all,captured,"pilot ordered membership",keys)
# Direct fit as in the source on the two chromosome-19 coverage rules.
d <- pilot_chromosome("chr19")
response <- pilot_response(d,1L,normal_reference(d))
design <- pilot_design(d$sites$code,d$sites$shift)
sm <- reticulate::import("statsmodels.api",convert=FALSE)
for (mode in c("both_strands","single_adjusted")) {
  use <- response$eligible[[mode]]
  y <- response$response[use,"pilot"]
  x <- design[use,]
  expected <- array_from_file(sm$OLS(y,x)$fit()$params)
  stopifnot(max(abs(lm.fit(x,y)$coefficients-expected))<1e-7)
}
cat(nrow(all),"ordered groups including each chromosome's assignment manifest\n")
save_comparison(do.call(rbind,tests),"verification/external/56pi0102.tsv")
