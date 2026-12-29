# 67_snp_blocks/section_67o3_depth_strata.R
# Are higher-depth positions in other ATAC libraries enriched for non-reference reads in a held-out mutant?
# Unit    A chr8 SNP and one held-out ATAC library.
# Inputs  67o sites and 67o2 counts. SNP_PILEUP_PANEL chooses candidates or the complete panel.
# Outputs 67_snp_blocks/pileup/{candidates,full}/{depth_assignments.tsv.gz,depth_quantiles.tsv,atac_strata.tsv}.
# From research/R run   Rscript 67_snp_blocks/section_67o3_depth_strata.R

source("shared/precision.R")
screen <- Sys.getenv("SNP_PILEUP_PANEL","candidates")
stopifnot(screen %in% c("candidates","full"))
out <- file.path("67_snp_blocks/pileup",screen)
panel <- if (screen=="full") "regional_positions" else "all_candidates"
sites <- readRDS(file.path(out,paste0(panel,".rds")))
folder <- file.path(out,"counts",panel)
mutants <- paste0("ATACmut",1:6)
ids <- c(paste0("ATACctrl",1:6),mutants)
data.table::setDTthreads(1L)

# 1. Exclude the insertion. The complete panel also requires at least
# six ALT classical strains and both B6 substrains REF. The candidate
# route can test the depth grouping only. The DNA discovery screen
# used five of the six mutants, so these sites are selection-biased.
region <- subset(sites,chrom=="chr8" & pos1>48e6 & pos1<=69e6 & !labN &
                  !(pos1>49.66e6 & pos1<=49.835e6))
if (screen=="full") region <- subset(region,n_classical>=6 & !b6sub_alt)
depth <- alt <- matrix(0L,nrow(region),length(ids),dimnames=list(region$pos1,ids))
for (id in ids) {
  d <- readRDS(file.path(folder,paste0(id,".rds")))
  d <- subset(d,chrom=="chr8" & pos1 %in% region$pos1)
  j <- match(d$pos1,region$pos1)
  stopifnot(!anyNA(j),!anyDuplicated(j))
  depth[j,id] <- d$n
  alt[j,id] <- d$nalt
}
print(colSums(depth))

# 2. The cutoffs exclude other-library zeros. Zero-depth sites can
# still belong to the lowest stratum if a held-out read covers them.
# An observation exactly on a cutoff belongs to the lower stratum.
place_sites <- function(id) {
  other <- rowSums(depth[,setdiff(ids,id),drop=FALSE])
  q <- as.numeric(quantile(other[other>0],c(.25,.75,.95),type=7))
  if (anyDuplicated(q)) stop("Repeated quartile boundaries for ",id," ",paste(q,collapse=","))
  group <- cut(other,breaks=c(-1,q,Inf),right=TRUE,labels=c("bottom25","25-75","75-95","top5"))
  data.frame(lib=id,pos1=region$pos1,depth_others=other,stratum=group,q25=q[1],q75=q[2],q95=q[3],
             alt=alt[,id],n=depth[,id],k=if (screen=="full") region$n_classical else NA_integer_)
}
first <- place_sites("ATACmut1")
print(with(first,table(stratum,n>0)))
assignment <- do.call(rbind,lapply(mutants,place_sites))
write_precise(assignment,file.path(out,"depth_assignments.tsv.gz"))
write_precise(unique(assignment[c("lib","q25","q75","q95")]),file.path(out,"depth_quantiles.tsv"))

# 3. The uncapped comparison was followed by a cap of 20 after a
# deep position appeared influential. Preserve both estimates. Only
# the full panel permits a heterozygous expectation based on k/11.
measure <- function(x) {
  cap <- pmin(1,20/x$n)
  fraction <- sum(x$alt)/sum(x$n)
  limited <- sum(x$alt*cap)/sum(x$n*cap)
  expected <- .5*sum(x$n*x$k/11)/sum(x$n)
  expected_limited <- .5*sum(x$n*cap*x$k/11)/sum(x$n*cap)
  data.frame(lib=x$lib[1],stratum=x$stratum[1],sites=nrow(x),reads=sum(x$n),
    alt_frac=fraction,level_vs_het=fraction/expected,level_vs_het_capped20=limited/expected_limited,
    alt=sum(x$alt),reads_capped=sum(x$n*cap),alt_capped=sum(x$alt*cap),alt_frac_capped=limited)
}
positive <- subset(assignment,n>0)
summary <- do.call(rbind,lapply(split(positive,positive[c("stratum","lib")],drop=TRUE),measure))
print(summary)
write_precise(summary,file.path(out,"atac_strata.tsv"))
cat("Saved observed strata for",screen,"in",out,"\n")
