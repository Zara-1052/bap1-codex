# 29_gene_timing/section_29gt10_site_minus_gene.R
# Which adult chromatin differences are larger at the summit than elsewhere in the same gene?
# Unit    one of six adult marks at three locations for every projected or refitted gene assignment
# Inputs  29gt06 complete profiles and 29gt08 gene_cross_weights
# Outputs 29_gene_timing/tables/ gene_cross_location and gene_cross_library
# From research/R in mariner_env run
# Rscript 29_gene_timing/section_29gt10_site_minus_gene.R

library(data.table)
setDTthreads(1L)
source("29_gene_timing/gene_positions.R")
out <- gene_root
input <- fixed_promoters()
d <- input$sites
weights <- fread(file.path(out,"gene_cross_weights.tsv.gz"))
draw <- resample_sides(d$chrom)
locations <- c("local","interior","tss")

# 29gt10.1  Hold gene identity, sample and draw constant across locations ----
# Compare the weighted means before log2. Use one shared set of
# chromosome samples to test direct local-minus-other differences.
estimates <- observed <- list()
for (group in unique(weights$scheme)) {
  subset <- weights[scheme==group]
  i <- match(d$landmark,subset$landmark)
  stopifnot(!anyNA(i),identical(d$id10,subset$id10[i]))
  w <- as.matrix(subset[i,.(high,low)])
  for (mark in change_marks) {
    ids <- gene_tracks$adult[[mark]]
    scores <- list()
    for (area in locations) {
      y <- input$profiles[[area]][,ids]
      signal <- between_contrast(y,w,draw,"ratio")
      scores[[area]] <- signal
      observed[[length(observed)+1L]] <- data.table(region=area,assay=mark,track=ids,
         condition=rep(c("ctrl","mut"),each=length(ids)%/%2L),
         upper=signal$upper,lower=signal$lower,ratio=signal$point,scheme=group)
    }

    # 29gt10.2  Subtract the two contrasts within each adult preparation ----
    # The difference of the local score from itself is zero. It has
    # no estimable independent-group variance.
    center <- scores$local
    for (area in locations) {
      y <- scores[[area]]
      value <- library_effect(y$point,y$sampled)
      difference <- library_effect(center$point-y$point,center$sampled-y$sampled)
      setnames(difference,paste0("local_minus_",names(difference)))
      estimates[[length(estimates)+1L]] <- cbind(area=area,assay=mark,value,difference,scheme=group)
    }
  }
}
comparisons <- rbindlist(estimates)
print(comparisons[scheme=="projection" & assay %in% c("me3","ac","ub"),
            .(assay,area,estimate,chr_low,chr_high,local_minus_estimate,local_minus_chr_low,local_minus_chr_high)])
write_precise(comparisons,file.path(out,"gene_cross_location.tsv"))
write_precise(rbindlist(observed),file.path(out,"gene_cross_library.tsv.gz"))
cat("Saved",nrow(comparisons),"adult spatial comparisons in",out,"\n")
