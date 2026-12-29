# 67_snp_blocks/earlier/section_67p12_empty_flanks.R
# Historical diagnostic. Can an empty flank table be read as absence of the haplotype?
# Unit    A library with observed sites in chromosome 8 Mb 49 or 50
# Inputs  67p2 regional aggregates and 67o4 gap coverage
# Outputs 67_snp_blocks/earlier/{flank_support,whole_window_fractions,empty_fields}.tsv
# From research/R run   Rscript 67_snp_blocks/earlier/section_67p12_empty_flanks.R

source("shared/precision.R")
out <- "67_snp_blocks/earlier"
tables <- "67_snp_blocks/regional"
potential <- read.delim("67_snp_blocks/tables/gap_coverage.tsv")
versions <- c("first","s11","k6")
schema <- c("segment","lib","genotype","alt","reads","alt_frac_capped")

# 67p12.1  Distinguish observed depth from candidate genetic markers
# Each Mb begins at the given number of million bases, in BED coordinates.
# A whole Mb with no data gives no observations on either side of the
# 49.66–49.835 Mb insertion. The converse cannot locate a covered SNP.
measured <- list()
availability <- list()
for (version in versions) {
  d <- read.delim(file.path(tables,version,"window_calls.tsv.gz"))
  nearby <- subset(d,chrom=="chr8" & mb %in% c(49L,50L))
  stopifnot(!anyDuplicated(nearby[c("lib","mb")]),all(nearby$nn>0))
  measured[[version]] <- data.frame(version=rep(version,nrow(nearby)),
    nearby[c("mb","lib","genotype")],alt=nearby$nalt,reads=nearby$n,
    alt_frac_capped=nearby$a/nearby$nn)
  for (window in 49:50) {
    region <- subset(nearby,mb==window)
    sites <- subset(potential,mb==window)
    before_b6_filter <- if (version=="k6") sites$ge6_notlabN else sites$shared11_notlabN
    availability[[length(availability)+1L]] <- data.frame(version,mb=window,
      before_b6_filter,libraries=nrow(region),reads=sum(region$n),alt=sum(region$nalt),
      depth_20=sum(region$nn>=20))
  }
}
support <- do.call(rbind,availability)
print(support)
write_precise(support,file.path(out,"flank_support.tsv"))
write_precise(do.call(rbind,measured),file.path(out,"whole_window_fractions.tsv"))

# 67p12.2  Rows alone cannot define an empty table
# The older program inferred the columns from the first record, then
# selected the capped ALT fraction for a library-by-segment display.
# Check both the inferred and the explicit field names. Neither branch
# introduces a single B6 call for an unmeasured library.
fields <- do.call(rbind,lapply(versions,function(version) {
  total <- nrow(measured[[version]])
  # A nonempty Mb 50 alone guarantees rows, independent of Mb 49.
  if (total>0 && !any(measured[[version]]$mb==50)) stop("Mb 49 needs the site list")
  assumed <- if (total>0) schema else character()
  data.frame(version,field=schema,inferred=schema %in% assumed,declared=TRUE,
             selected_for_display=schema %in% c("lib","segment","alt_frac_capped"))
}))
print(subset(fields,selected_for_display))
write_precise(fields,file.path(out,"empty_fields.tsv"))
cat("Saved whole-window support and the historical display inputs to",out,"\n")
