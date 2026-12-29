# Rscript verification/external/check_70i_direct.R
# Direct check of the three gene lists most sensitive to the threshold.
# Start with unrounded track sums for each chromosome, including chrX.
# Hold gene membership fixed while changing denominator, precision or both.
source("verification/core/compare.R")
source("shared/precision.R")
source("shared/measurements.R")
old <- "../investigations/tet_reference/historical"
lab <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/biomodal/downstream",
          "plots/visualizations/tables")
folder <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/development/purkinje")
tracks <- read_tsv("70_purkinje/tables/track_groups.tsv")
sites <- read_tsv(file.path(old,"tet_ko_gene_signal.tsv"))
summary <- read_tsv("70_purkinje/tables/downstream_correlations.tsv")
genes <- read_tsv(file.path(lab,"diffbind_gene_level_all_marks.tsv"))
measurements <- read_tsv("70_purkinje/tables/body_signals.tsv.gz")
stopifnot(identical(sites$gene,measurements$gene))
data.table::setDTthreads(1L)
# Sum strand values directly for each coordinate range, bypassing
# the historical prefix-sum order and avoiding fractional cancellations.
by_gene <- list()
for (chr in paste0("chr",c(1:19,"X"))) {
  selected <- sites[sites$chr==chr, ]
  numbers <- list()
  for (age in c("adult","tko")) for (mark in c("m","h")) {
    path <- file.path(folder,tracks$file[tracks$age==age & tracks$mark==mark])
    z <- read_bigwig(path,chr)
    i <- findInterval(selected$start-1L,z$start,left.open=TRUE)
    j <- findInterval(selected$end,z$start,left.open=TRUE)
    total <- vapply(seq_along(i),function(k) {
      if (j[k]==i[k]) return(0)
      sum(z$value[(i[k]+1L):j[k]])
    },0)
    numbers[[paste(age,mark,sep="_")]] <- total
  }
  by_gene[[chr]] <- data.frame(gene=selected$gene,numbers)
  cat(chr,nrow(selected),"direct sums\n")
}
d <- merge(genes[c("gene","delta_ratio")],sites,by="gene")
d <- merge(d,do.call(rbind,by_gene),by="gene")
d$unfloored <- with(d,tko_h/(tko_h+tko_m)-adult_h/(adult_m+adult_h))
d$rounded <- with(d,hmc_ko/(mc_ko+hmc_ko)-hmc_wt/(mc_wt+hmc_wt))
sets <- list(Neuronal="61_neuronal_gene_set.tsv",Coordinated="mecp2_coordinated_genes.tsv",
             Broad="72_neuronal_gene_set_go_derived.tsv",Synapse="76_synapse_axon_gene_set.tsv")
out <- list()
for (key in names(sets)) {
  use <- d$gene %in% read_tsv(file.path(lab,sets[[key]]))$gene
  original <- use & is.finite(d$delta_ratio_tet)
  fixed <- original & is.finite(d$unfloored)
  rounded <- original & is.finite(d$rounded)
  same <- fixed & rounded
  fit <- function(mask,value) {
    x <- d$delta_ratio[mask]
    y <- d[[value]][mask]
    x <- rank(x)-mean(rank(x))
    y <- rank(y)-mean(rank(y))
    sum(x*y)/sqrt(sum(x^2)*sum(y^2))
  }
  out[[key]] <- data.frame(set=key,n_original=sum(original),n_fixed=sum(fixed),n_rounded=sum(rounded),
    original=fit(original,"delta_ratio_tet"),same_genes=fit(fixed,"delta_ratio_tet"),
    no_floor=fit(fixed,"unfloored"),rounded=fit(rounded,"rounded"),
    same_support_count=sum(same),same_full=fit(same,"unfloored"),same_rounded=fit(same,"rounded"))
}
result <- do.call(rbind,out)
print(result)
write_precise(result,"verification/external/70i_direct.tsv")
for (j in 1:2) {
  label <- result$set[j]
  a <- summary[summary$source=="61f" & summary$group==label, ]
  x <- a[a$spec=="floor_all by_name", ]
  y <- a[a$spec=="unfloored_all by_name", ]
  stopifnot(result$n_fixed[j]==y$n,result$n_original[j]==x$n,
       abs(x$rho-result$original[j])<1e-12,abs(y$rho-result$no_floor[j])<1e-8)
}
