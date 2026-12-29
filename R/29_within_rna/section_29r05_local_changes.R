# 29_within_rna/section_29r05_local_changes.R
# Does the side with a larger local chromatin change also lose more RNA?
# Unit    A gene's high-minus-low contrast or a pooled contrast in one library.
# Inputs  29c15 block profiles, 29r03 counts and 29r04 paired weights and draws.
# Outputs 29_within_rna/tables/within_rna_{effects,samples,genes}, contrast
#         designs and gene-level directions for every support threshold.
# From research/R in mariner_env run
# Rscript 29_within_rna/section_29r05_local_changes.R

library(data.table)
setDTthreads(1L)
source("29_within_rna/position_estimates.R")
out <- "29_within_rna/tables"
profiles <- readRDS("29_coding/tables/profiles_initial_map30.rds")
d <- profiles$blocks
rna <- rna_input(d,out)
weights <- fread(file.path(out,"within_rna_weights.tsv.gz"))
draws <- as.matrix(fread(file.path(out,"chromosome_draws.tsv.gz")))
cutoffs <- c(5000L,10000L,15000L)

# 29r05.1  Follow one gene and every adult RNA library ----
# High and low refer to relative chromatin changes, not to which end
# of the gene a position occupies. Positive means relatively more RNA
# on the high side in mutants, negative means relatively less.
w <- restore_positions(d,weights[driver=="k36" & minimum_bp==10000L])
group <- gene_terms(d,w)
id1 <- group$genes$id[1L]
rows <- which(d$id==id1 & rowSums(w)>0)
fragments <- rna$measurements$sense
print(cbind(rna$blocks[rows,.(id,name,strand,block,start,end,intron_bp)],
            w[rows,],fragments[rows,c(1L,8L)]))
print(library_design(rna$samples))
score <- rna_measurement(fragments,rna$blocks$intron_bp,"meanlog")
first <- position_effect(score,"difference",w,group,rna$samples,draws)
print(first$genes[id==id1])
print(first$samples)
print(first$effects)

# 29r05.2  Compare mean log-density differences with a pooled ratio ----
# The first estimates the weighted mean within-gene difference after a
# half-fragment offset. The second pools densities first. Highly expressed
# genes have greater influence on this ratio. Library depth cancels on
# both scales because the two arms have identical gene mass.
crude <- rna_measurement(fragments,rna$blocks$intron_bp,"ratio")
second <- position_effect(crude,"ratio",w,group,rna$samples,draws)
print(second$effects)

# 29r05.3  Reuse the same locations for RNA variants and independent marks ----
# Preserve all sample scores and gene signs. Within each assay, adjust
# the mutant-minus-control contrast for documented sample strata. The
# chromosome intervals hold the observed library assignments fixed.
results <- samples <- selected_genes <- contributions <- designs <- list()
for (assay in c("k36","me1")) {
  panels <- assay_panels(profiles,rna,assay)
  for (limit in cutoffs) {
    w <- restore_positions(d,weights[driver==assay & minimum_bp==limit])
    stopifnot(!any(w[rna$blocks$intron_bp<limit,,drop=FALSE]>0))
    group <- gene_terms(d,w)
    for (tag in names(panels)) {
      panel <- panels[[tag]]
      s <- panel$sample
      designs[[s$key[1L]]] <- library_design(s)
      for (definition in names(panel$data)) {
        stamp <- data.table(driver=assay,minimum_bp=limit,source=tag,measure=definition)
        values <- panel$data[[definition]]
        test <- position_effect(values,if (definition=="ratio") "ratio" else "difference",
                                w,group,s,draws)
        record <- test$effects
        if (tag %in% rna_labels) {
          undetected <- crossprod(w,1*(rna$measurements[[tag]]==0))
          record[,zero_upper:=mean(undetected[1L,])]
          record[,zero_lower:=mean(undetected[2L,])]
          if (limit==10000L && definition=="meanlog")
            selected_genes[[length(selected_genes)+1L]] <- cbind(test$genes,stamp)
        }
        results[[length(results)+1L]] <- cbind(stamp,record)
        samples[[length(samples)+1L]] <- cbind(test$samples,stamp)
        contributions[[length(contributions)+1L]] <- test$genes[,.(id,local_difference,mass)]
      }
    }
  }
}
effects <- rbindlist(results,fill=TRUE)
print(effects[minimum_bp==10000L & source %in% c("adult","sense","opposite"),
     .(driver,source,measure,n_genes,n_blocks,estimate,low,high,chr_low,chr_high)])
write_precise(effects,file.path(out,"within_rna_effects.tsv"))
write_precise(rbindlist(samples),file.path(out,"within_rna_samples.tsv.gz"))
write_precise(rbindlist(selected_genes),file.path(out,"within_rna_genes.tsv.gz"))
write_precise(rbindlist(contributions,idcol="index"),file.path(out,"gene_contributions.tsv.gz"))
saveRDS(designs,file.path(out,"library_designs.rds"))
cat("Saved",nrow(effects),"estimates and gene-level contributions in",out,"\n")
