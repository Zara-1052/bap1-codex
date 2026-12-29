# 29_position/section_29ps06c_exact_ties.R
# Are the smallest nonzero collection differences genuine changes in read fraction?
# Unit    a gene, a mark and one collection or the pooled adult panel, checked in each of 36 splits
# Inputs  29ps03 matched pairs, 29ps05–06b gene profiles, 29c12 integer midpoint counts and block widths
# Outputs 29_position/tables/ integer tie proofs, count-based gene profiles and all corrected direction flags
# From research/R in mariner_env run
# Rscript 29_position/section_29ps06c_exact_ties.R

library(data.table)
setDTthreads(1L)
source("29_position/pair_effects.R")
source("29_position/count_ties.R")
out <- position_root
prefix <- pair_prefix("initial")
earlier <- fread(file.path(out,"historical_gene_directions.tsv.gz"),dec=".")
independent <- fread(paste0(prefix,"genes.tsv.gz"),dec=".")
pairs <- readRDS(paste0(prefix,"positions.rds"))
panel <- readRDS(paste0(prefix,"measured.rds"))
genes <- panel$genes
stopifnot(identical(genes$id,earlier$id),identical(genes$id,independent$id))
weights <- panel$weights[["sequence_none_raw half"]]
corrected <- copy(genes)
corrected[,weight:=as.vector(rowsum(weights,panel$index))]
pairs_checked <- audit <- sample_counts <- list()
priority <- 1e-8

# 29ps06c.1  Reconstruct high-side fractions from integer counts ----
# Library depth cancels before division. This removes the
# two independent scaling and rounding steps in 04–06.
# Stage 'all' uses the same sequence-only comparison for
# these four assays. Verify that identity before proceeding.
extended <- readRDS(paste0(pair_prefix("all"),"positions.rds"))
stopifnot(identical(pairs$gene,extended$gene),all(pairs$high==extended$high & pairs$low==extended$low),
          all(pairs$sequence_none_raw==extended$sequence_none_raw))
for (mark in c("early","adult","me1","ac")) {
  sample <- panel$metadata[[mark]]
  counts <- fread(file.path(study_tables,paste0("me1_blocks_",mark,"_counts.tsv.gz")))[mode=="map30"]
  h <- match(pairs$high,counts$block)
  l <- match(pairs$low,counts$block)
  stopifnot(!anyNA(h),!anyNA(l),identical(pairs$gene,counts$id[h]),identical(pairs$gene,counts$id[l]))
  n <- as.matrix(counts[,sample$key,with=FALSE])
  storage.mode(n) <- "double"
  ratio <- count_fraction(n,counts$bp,h,l)
  value <- ratio$share
  stopifnot(max(abs(value-panel$assays[[mark]]))<1e-10)
  days <- split(seq_len(nrow(sample)),as.character(sample$collection))
  periods <- c(list(overall=seq_len(nrow(sample))),days)
  for (day in names(periods)) {
    a <- periods[[day]]
    field <- if (day=="overall") mark else paste(mark,day,sep="_")
    signs <- ifelse(sample$condition[a]=="ctrl",-1,1)
    stopifnot(sum(signs)==0)
    # Subtract within the nominated pair before applying its
    # weight. A pair with identical fractions is now exactly zero.
    change <- group_change(value[,a])
    revised <- as.vector(rowsum(change*weights,panel$index))/corrected$weight

    # 29ps06c.2  Require an exact equality in every split ----
    # The numerical threshold identifies cases to investigate.
    # It never decides a sign. Reconstruct the exact difference
    # of the two means by adding integer fractions instead.
    pre <- earlier[[field]]
    native <- independent[[field]]
    check <- which(abs(pre)<priority | abs(native)<priority | abs(revised)<priority |
                  sign(pre)!=sign(revised) | sign(native)!=sign(revised))
    for (j in check) {
      take <- which(panel$index==j)
      proof <- t(vapply(take,function(i)exact_difference(ratio$upper[i,a],ratio$lower[i,a],signs),numeric(2)))
      stopifnot(nrow(proof)==36L)
      exact <- all(proof[,1L]==0)
      key <- cbind(genes[j,.(id,name)],marker=mark,collection=day)
      pairs_checked[[length(pairs_checked)+1L]] <- cbind(key,pairs[take,.(split,high,low)],as.data.table(proof))
      for (position in unique(c(h[take],l[take]))) {
        sample_counts[[length(sample_counts)+1L]] <- cbind(key,block=counts$block[position],
             bp=counts$bp[position],sample=sample$key[a],condition=sample$condition[a],
             fragments=as.numeric(n[position,a]))
      }
      if (exact) revised[j] <- 0 else if (sign(pre[j])!=sign(revised[j])) {
        print(key)
        stop("A sign discrepancy remains after using the physical counts")
      }
      audit[[length(audit)+1L]] <- cbind(key,source=pre[j],native=native[j],corrected=revised[j],
                                      all_pairs_tied=exact)
    }
    corrected[,(field):=revised]
  }
}

# 29ps06c.3  Keep the uncertain numerical decision visible ----
# A positive shift in every collection requires three strict
# inequalities for adult H3K27me3. A single tie is enough to
# prevent that classification even if the pooled shift is positive.
ties <- rbindlist(audit)
print(ties[source!=0 | native!=0])
print(corrected[name=="Nup210",c("id","name",grep("^adult",names(corrected),value=TRUE)),with=FALSE])
write_precise(ties,file.path(out,"collection_ties.tsv"))
write_precise(rbindlist(pairs_checked),file.path(out,"collection_tie_proofs.tsv.gz"))
write_precise(rbindlist(sample_counts),file.path(out,"collection_tie_counts.tsv.gz"))
write_precise(corrected,file.path(out,"corrected_gene_directions.tsv.gz"))
cat("Saved",nrow(ties),"exact arithmetic checks in",out,"\n")
