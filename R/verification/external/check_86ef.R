# Rscript verification/external/check_86ef.R
# Integer and DNA measurements exact. Allow 1e-10 absolute and
# 1e-11 relative for fitted RNA and CA models and pooled track means.
# No error is allowed in rank, group, support or direction.
source("verification/core/compare.R")
source("shared/formats.R")
source("86_chemical_balance/gene_pairs.R")
old <- "../investigations/discordance/results"
proof <- "verification/external/iterations/86"
data.table::setDTthreads(1L)
tests <- list()
d <- readRDS(file.path(chemistry_tables,"chemistry_link.rds"))
y <- read_parquet(file.path(old,"chemistry_link.parquet"))
modeled <- c("CA_d_raw","CA_d_quantile","CA_edger_logFC","CA_d_subtract_lambda","CA_d_ols_lambda",
             "CY_d_raw","log2FoldChange","baseMean","CAC")
tests$genes <- compare_tables(d,y,"linked measurements",NULL,modeled,1e-10,1e-11)
ref <- read_parquet(file.path(proof,"ranks.parquet"))
x <- read_tsv(file.path(chemistry_tables,"gene_associations.tsv"))
labels <- c("genes","predictor","CG_evaluation","metric")
measures <- c("rho","genome_lo","genome_hi")
tests$effect <- compare_tables(x,file.path(old,"gene_associations.tsv"),"reported rho",labels,measures,1e-11)
tests$unrounded <- compare_tables(x,read_parquet(file.path(proof,"gene_associations.parquet")),
                                   "unrounded rho",labels,measures,1e-11)
hash <- function(x) digest::digest(x,algo="sha256",serialize=FALSE)
ranks <- function(x) hash(writeBin(as.numeric(rank(x,ties.method="average")),raw(),size=8L,endian="little"))
cohorts <- gene_cohorts(d)
signature <- dplyr::bind_rows(lapply(seq_len(nrow(x)),function(i) {
  r <- x[i, ]
  a <- paired_measurements(d[cohorts[[r$genes]], ],r$predictor,r$metric)
  data.frame(r[labels],n=nrow(a),genes_sha=hash(charToRaw(paste0(a$gene_id,"\n",collapse=""))),
             x_sha=ranks(a$predictor),y_sha=ranks(a$effect))
}))
tests$ranks <- compare_tables(signature,ref[names(signature)],"ordered genes and exact ranks",labels)
deletions <- read_tsv(file.path(chemistry_tables,"gene_deletions.tsv"))
tests$omissions <- compare_tables(deletions,ref[!is.na(ref$chr1),names(deletions)],"reranked",
                                      c("genes","predictor","metric"),autosomes,1e-11)
write_precise(signature,"verification/external/86ef_inputs.tsv")
save_comparison(do.call(rbind,tests),"verification/external/86ef.tsv")
