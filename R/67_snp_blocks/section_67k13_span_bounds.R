# 67_snp_blocks/section_67k13_span_bounds.R
# How much can the allelic test change when a read contributes only once?
# Unit    One candidate base, alignment or template within a span and RNA library.
# Inputs  67k4–5 DNA candidates, 67k7 totals, 67k9 possible subsets and 67k11–12 support.
# Outputs 67_snp_blocks/tables/ase_{site_constraints,unit_backgrounds,unit_tests,unit_ranges}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67k13_span_bounds.R

source("shared/precision.R")
out <- "67_snp_blocks/tables"
summary <- "67_snp_blocks/alleles_from_summary"
sites <- read.delim(file.path(out,"ase_possible_counts.tsv"))
aligned <- read.delim(file.path(out,"ase_alignment_sites.tsv"))
possible <- read.delim(file.path(out,"ase_compatible_sites.tsv"))
selected <- read.delim(file.path(out,"ase_conditional_members.tsv"))
gene_counts <- read.delim(file.path(out,"ase_observation_units.tsv"))
totals <- read.delim(file.path(summary,"ase_span.tsv"))
limits <- subset(read.delim(file.path(out,"ase_limits.tsv")),!repaired)
data.table::setDTthreads(1L)

# 1. The 20-observation rule and the list of *unreported* genes
# constrain the eligible sites. A single base with >=20 observations
# inside an unreported gene cannot be part of the original panel.
# At Galnt7, one such site has 28 ALT and no REF observations.
unreported <- subset(limits,!paste(start_mb,gene_symbol) %in% paste(selected$start_mb,selected$gene))
sites$in_unreported_gene <- FALSE
for (i in which(sites$rna_reads>=20L)) {
  s <- sites[i,]
  sites$in_unreported_gene[i] <- with(unreported,any(start_mb==s$start_mb & s$pos0>=start-1L & s$pos0<end))
}
sites$excluded_by_gene <- sites$in_unreported_gene & sites$rna_reads>=20L
print(subset(sites,excluded_by_gene))

# 2. The ALT observations excluded by that rule account for the
# entire observed ALT excess. Every remaining ALT-bearing position
# must therefore be included, conditional on the historical totals
# and filters. Keep the zero-ALT candidates undetermined except
# where a reported gene constrains their membership.
key <- function(x) paste(x$start_mb,x$pos0)
in_gene <- key(sites) %in% key(possible)
required <- key(sites) %in% key(selected)
stopifnot(!any(required & sites$excluded_by_gene))
sites$assignment <- ifelse(sites$excluded_by_gene | (in_gene & !required),"excluded",
                           ifelse(required | sites$rna_alt>0,"included","unknown"))
for (i in seq_len(nrow(totals))) {
  z <- subset(sites,start_mb==totals$start_mb[i])
  stopifnot(sum(z$rna_alt[z$assignment=="included"])==totals$rna_alt[i])
}
write_precise(sites,file.path(out,"ase_site_constraints.tsv"))
print(aggregate(cbind(rna_reads,rna_alt)~start_mb+assignment,sites,sum))

# 3. A conservative range permits selection of individual unknown
# REF observations even if they came from the same position. The
# smallest denominator uses already represented units first, then
# the highest multiplicities. The largest uses distinct new units.
# This relaxation can widen the range. It cannot exclude a true total.
background_range <- function(span,unit) {
  z <- subset(sites,start_mb==span$start_mb & assignment!="excluded")
  reads <- subset(aligned,pos0 %in% z$pos0)
  id <- paste(reads$lib,reads[[unit]])
  must <- reads$pos0 %in% z$pos0[z$assignment=="included"]
  extra <- span$rna_reads-sum(must)
  stopifnot(extra>=0L,extra<=sum(!must),!any(reads$alt[!must]))
  # Every observation on a retained alignment or template agrees
  # in direction here, so no mixed call needs to be resolved.
  if (length(intersect(id[reads$alt],id[!reads$alt]))) stop("Mixed allele assignments for ",unit)
  known <- unique(id[must])
  options <- id[!must]
  shared <- options %in% known
  sizes <- sort(as.integer(table(options[!shared])),decreasing=TRUE)
  need <- max(0L,extra-sum(shared))
  fewest <- if (need==0L) 0L else which(cumsum(sizes)>=need)[1]
  most <- min(extra,length(sizes))
  n <- length(known)+seq.int(fewest,most)
  a <- length(unique(id[reads$alt]))
  data.frame(start_mb=span$start_mb,unit,known=length(known),extra,alt=a,n,p0=a/n)
}
bounds <- do.call(rbind,lapply(seq_len(nrow(totals)),function(i)
  rbind(background_range(totals[i,],"alignment"),background_range(totals[i,],"template"))))
print(aggregate(cbind(n,p0)~start_mb+unit,bounds,range))
write_precise(bounds,file.path(out,"ase_unit_backgrounds.tsv"))

# 4. Retest every integer denominator in the bound. A change in the
# eligibility rule can remove a gene from the within-span family.
# These are sensitivities. A read or template is still not a mouse.
results <- do.call(rbind,lapply(seq_len(nrow(bounds)),function(i) {
  b <- bounds[i,]
  d <- subset(gene_counts,start_mb==b$start_mb & unit==b$unit & meets_depth)
  p <- mapply(function(a,n) stats::binom.test(a,n,p=b$p0)$p.value,d$alternate,d$count)
  data.frame(b[rep(1L,nrow(d)),],gene=d$gene,reads=d$count,observed_alt=d$alternate,
             p,q=p.adjust(p,"BH"),nominal=p<.05)
}))
ranges <- do.call(rbind,lapply(split(results,results[c("start_mb","gene","unit")],drop=TRUE),function(d)
  data.frame(d[1,c("start_mb","gene","unit","reads","observed_alt")],
    min_p=min(d$p),max_p=max(d$p),min_q=min(d$q),max_q=max(d$q),
    ever_nominal=any(d$nominal),always_nominal=all(d$nominal))))
print(subset(ranges,ever_nominal | gene %in% c("Gpm6a","Dctd","Rwdd4a")))
write_precise(results,file.path(out,"ase_unit_tests.tsv"))
write_precise(ranges,file.path(out,"ase_unit_ranges.tsv"))
cat("Saved conditional ranges for",nrow(ranges),"gene-by-span and unit comparisons in",out,"\n")
