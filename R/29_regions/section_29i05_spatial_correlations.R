# 29_regions/section_29i05_spatial_correlations.R
# Does normal developmental H3K27me3 at the center or in surrounding tiles better track the adult response?
# Unit    a pair of observed summit-level variables with optional deletion of whole chromosomes
# Inputs  29i04 aligned measurements and 29j01 primary memberships
# Outputs 29_regions/tables/ rank, uncertainty and active-site summaries for each requested population
# From research/R in mariner_env run
# Rscript 29_regions/section_29i05_spatial_correlations.R

library(data.table)
setDTthreads(1L)
source("29_regions/regional_measurements.R")
source("29_reference/reference_alignment.R")
population <- match.arg(Sys.getenv("BAP1_REGIONAL_POPULATION","primary"),c("primary","gain","other","public"))
out <- if (population=="primary") regional_root else file.path(regional_root,"additional")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
public <- c("center_P7","center_P12","center_P21","center_P21mP7","center_P21mP12")
for (zone in c("near","outer")) {
  for (label in c("P7","P12","P21","P21mP7","P21mP12"))
    public <- c(public,paste(zone,label,sep="_"),paste(zone,"gap",label,sep="_"))
  public <- c(public,paste(zone,c("P21mP7_IP","P21mP7_input","P21mP12_IP","P21mP12_input"),sep="_"))
}
outcomes <- c("me3_d","center_me3_d","near_me3_d","outer_me3_d","near_focal_me3_d","outer_focal_me3_d",
              "center_e_me3_d","center_k36me2_d","center_ub_d","center_ac_d","center_P21mP7_ac","center_P21mP7_k36")
fields <- unique(c(public,paste0(public,"_A"),paste0(public,"_B"),outcomes))
d <- regional_sites(population,c("center","near","outer"),fields)

# 29i05.1  Start with the measured summit and the independent developmental signal ----
# The local me3_d response is defined in 4,001 bp. The center
# measure averages five complete tiles. Both align to the same
# H2AK119ub gain but represent different footprints.
print(d[1:3,.(landmark,me3_d,center_me3_d,center_P21mP7,outer_P21mP7)])
print(cor(d$outer_P21mP7,d$me3_d,method="spearman",use="complete.obs"))

# 29i05.2  Re-rank after excluding missing windows for each test ----
# The last comparison for each measure assesses a disjoint input
# split. The 95 percent intervals apply a Fisher-transform jackknife
# for that split and the first six laboratory responses.
rank_associations <- function(exposure) {
  pairs <- data.table(x=c(rep(exposure,length(outcomes)),paste0(exposure,"_A")),
                      y=c(outcomes,paste0(exposure,"_B")),
                      test=c(rep("response",length(outcomes)),"agreement"))
  rbindlist(lapply(seq_len(nrow(pairs)),function(i) {
    x <- d[[pairs$x[i]]]
    y <- d[[pairs$y[i]]]
    present <- is.finite(x) & is.finite(y)
    interval <- i<=6L || pairs$test[i]=="agreement"
    result <- rank_interval(x[present],y[present],d$chrom[present],interval)
    cbind(data.table(region=exposure),pairs[i],result)
  }))
}
comparisons <- parallel::mclapply(public,rank_associations,mc.cores=workers)
bad <- which(!vapply(comparisons,is.data.frame,TRUE))
if (length(bad)) stop(public[bad[1L]]," ",comparisons[[bad[1L]]])
correlations <- rbindlist(comparisons)
print(correlations[region %in% c("center_P21mP7","outer_P21mP7") &
                     (test=="agreement" | y %in% c("me3_d","outer_focal_me3_d"))])
write_precise(correlations,file.path(out,paste0("regional_correlations_",population,".tsv")))
fields <- c("landmark","chrom","center","held","direction","me3_d","ub_d","ac_d","k36me2_d","e_me3_d")
if (population=="primary") fields <- c(fields,"early","k36","relative_new","ring_gain")
fields <- unique(c(fields,outcomes,public))
write_precise(d[,..fields],file.path(out,paste0("regional_summary_",population,".tsv.gz")),digits=8L)
cat("Saved",nrow(d),"observations for",population,"under",out,"\n")
