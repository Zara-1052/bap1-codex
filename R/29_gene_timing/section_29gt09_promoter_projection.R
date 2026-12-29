# 29_gene_timing/section_29gt09_promoter_projection.R
# Does the H3K27me3 difference extend from an intragenic summit to the start or rest of its gene?
# Unit    one chromatin measurement on a region-specific or common set of expressed genes
# Inputs  29gt03 expressed weights and 29gt06 promoter, summit, interior and whole-gene measurements
# Outputs 29_gene_timing/tables/ gene_locations, gene_location_library and gene_location_timing
# From research/R in mariner_env run
# Rscript 29_gene_timing/section_29gt09_promoter_projection.R

library(data.table)
setDTthreads(1L)
source("29_gene_timing/gene_positions.R")
out <- gene_root
input <- profile_genes()
d <- input$sites
weights <- expressed_weights(d)
masks <- input$masks
common <- masks$tss & masks$interior
for (area in c("local","tss","interior")) masks[[paste0(area,"_common")]] <- common
print(vapply(masks,sum,0))

# 29gt09.1  Project without refitting when measurement support changes ----
# Compare the region-specific support to the same three intervals
# in the 701 genes. Each arm's mass is renormalized independently
# after the restriction and within each chromosome resample.
compare_region <- function(area) {
  i <- masks[[area]]
  where <- sub("_common$","",area)
  sample <- input$profiles[[where]][i,]
  w <- weights[i,]
  mass <- colSums(w)
  w <- sweep(w,2L,mass,"/")
  meta <- data.table(contrast="all_expressed",area=area,n=sum(i),upper_mass=mass[1L],lower_mass=mass[2L],
                     effective_upper=1/sum(w[,1L]^2),effective_lower=1/sum(w[,2L]^2))
  draw <- resample_sides(d$chrom[i])
  profiles <- library <- me3 <- list()
  for (age in names(gene_marks)) for (mark in gene_marks[[age]]) {
    ids <- gene_tracks[[age]][[mark]]
    y <- sample[,ids]
    stopifnot(all(is.finite(y)),min(y)>=0)
    for (scale in c("ratio","meanlog")) {
      values <- between_contrast(y,w,draw,scale,pseudo=1)
      key <- cbind(meta,stage=age,mark=mark,measure=scale)
      effect <- library_effect(values$point,values$sampled)
      high <- values$upper
      low <- values$lower
      stopifnot(all(high>0),all(low>0))
      if (scale=="ratio") {
        high <- log2(high)
        low <- log2(low)
      }
      upper <- group_change(matrix(high,nrow=1L))
      lower <- group_change(matrix(low,nrow=1L))
      stopifnot(abs(upper-lower-effect$estimate)<1e-8)
      profiles[[length(profiles)+1L]] <- cbind(key,effect,upper_effect=upper,lower_effect=lower)
      if (mark %in% c("me3","ac"))
        library[[length(library)+1L]] <- cbind(key,track=ids,upper=values$upper,lower=values$lower,
                                               comparison=values$point)
      if (mark=="me3") me3[[scale]][[age]] <- values$point
    }
  }
  by_age <- rbindlist(lapply(me3,function(z)age_effect(z$P12,z$adult)),idcol="measure")
  list(estimates=rbindlist(profiles),samples=rbindlist(library),ages=cbind(meta,by_age),me3=me3)
}
measured <- setNames(lapply(names(masks),compare_region),names(masks))
estimates <- rbindlist(lapply(measured,"[[","estimates"))
print(estimates[stage=="adult" & mark=="me3" & measure=="ratio",
                .(area,n,estimate,low,high,chr_low,chr_high)])

# 29gt09.2  Test a difference in age effects on common genes ----
# Subtract the promoter or interior contrast inside each library.
# Then compare the two independent age groups.
timing <- lapply(measured,"[[","ages")
for (other in c("tss_common","interior_common")) for (scale in c("ratio","meanlog")) {
  a <- measured$local_common$me3[[scale]]
  b <- measured[[other]]$me3[[scale]]
  delta <- age_effect(a$P12-b$P12,a$adult-b$adult)
  timing[[paste(other,scale)]] <- cbind(contrast="all_expressed",area=paste0("local_minus_",other),
                                      n=sum(common),measure=scale,delta)
}
age_tests <- rbindlist(timing,fill=TRUE)
print(age_tests[measure=="ratio",.(area,early,adult,interaction,low,high)])
write_precise(estimates,file.path(out,"gene_locations.tsv.gz"))
write_precise(rbindlist(lapply(measured,"[[","samples")),file.path(out,"gene_location_library.tsv.gz"))
write_precise(age_tests,file.path(out,"gene_location_timing.tsv"))
cat("Saved",nrow(estimates),"mark comparisons and",nrow(age_tests),"age effects in",out,"\n")
