# 59_cerebellar_dnmt/section_59dn02_common_and_single.R
# Which sparse observations can estimate total modification or a strand difference?
# Unit: a covered CpG or a shared window within one chromosome and library.
# Inputs: 59dn01 chromosome panels with Gabel and He strands, score table.
# Outputs: 59_cerebellar_dnmt/products/chr*.rds and tables/contribution_sizes.tsv.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn02_common_and_single.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/chromosome_totals.R")
dir.create(dnmt_products,showWarnings=FALSE)
scores <- dnmt_scores()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. With two measured sides the gap is their direct difference.
# With only the plus side, use twice its deviation from the He mean.
# A minus-only observation has the opposite sign. The assumption about
# the He level is one reason to keep this as a sensitivity analysis.
d <- dnmt_panel("chr19")
x <- dnmt_matrix(d,scores)
p <- strand_percent(d$g)
n <- d$g[,,,"n"]
he <- normal_he(d$he)
sets <- individual_modes(1,n,p,he)
example <- sparse_dyads("He",sets$He,d,p[,1,],n[,1,],x,he,d$g[,1,,"m"])
i <- head(which(dnmt_member(example$tags,"gain","11")))
print(data.frame(pos=example$pos[i],example$observed[i,],He_mean=rowMeans(he[example$site[i],]),
                     example$y[i,c("T","placed_T","gap","imbalance")]))
print(sparse_contribution(example,"He",dnmt_member(example$tags,"gain","11"))$counts)

# 2. In each sparse sample keep all observed totals, apply each
# of the two independent centering signals, and compare with paired
# dyads. Unit pairs have exactly one observation on each strand.
chromosome_terms <- function(chr) {
  panel <- dnmt_panel(chr)
  design <- dnmt_matrix(panel,scores)
  rates <- strand_percent(panel$g)
  depth <- panel$g[,,,"n"]
  normal <- normal_he(panel$he)
  series <- list()
  for (j in seq_along(dnmt_names)) {
    sample <- dnmt_names[j]
    eligibility <- individual_modes(j,depth,rates,normal)
    for (mode in names(eligibility)) {
      reference <- switch(mode,He=normal,He_single=normal,WT8ref=rates[,5,],NULL)
      q <- sparse_dyads(mode,eligibility[[mode]],panel,rates[,j,],depth[,j,],design,
                        reference,modified=panel$g[,j,,"m"])
      series[[paste(mode,sample)]] <- all_contributions(q,mode,sample)
    }
  }
  # 3. Test all four control-deletion pairs. In one comparison only
  # common sides contribute. The other allows different dyads if both
  # mice cover the same window. No pairing of animals is assumed.
  for (j in seq_len(nrow(dnmt_pairs))) {
    a <- dnmt_pairs$control[j]
    b <- dnmt_pairs$deletion[j]
    sample <- pair_name(a,b)
    common <- depth[,a,]>0 & depth[,b,]>0
    keep <- rowSums(common)>0L
    change <- sparse_dyads("same_strand",keep,panel,rates[,b,]-rates[,a,],common,design)
    means <- common_windows(panel,rates,depth,a,b)
    series[[paste("same_strand",sample)]] <- all_contributions(change,"same_strand",sample)
    series[[paste("same_window",sample)]] <- all_contributions(means,"same_window",sample)
  }
  saveRDS(series,file.path(dnmt_products,paste0(chr,".rds")))
  cat(chr,length(series),"sets of strand or window measurements\n")
  bind_rows(lapply(series,function(q)
    data.frame(chrom=chr,q$labels[1,c("mode","sample")],units=length(q$site),fits=length(q$estimates))))
}
parts <- parallel::mclapply(autosomes,chromosome_terms,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])
coverage <- bind_rows(parts)
print(coverage %>% filter(sample=="flox1") %>% group_by(mode) %>% summarize(units=sum(units)))
write_precise(coverage,file.path(dnmt_tables,"contribution_sizes.tsv"))
cat(nrow(coverage),"chromosome selections saved in",dnmt_products,"\n")
