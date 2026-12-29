# 29_marker/section_29m07_signal_ranks.R
# Even without a peak call, how abundant is each mark over the whole span?
# Unit    One reported RefSeq region in an assay, genotype and count definition.
# Inputs  29c12 counts and library depths, 29m04 regions and 29m05 weights.
# Outputs 29_marker/tables/marker_checked_initial_{density,rates,means,examples}
#         and whole_profiles.rds with the exact per-sample density matrices.
# From research/R in mariner_env run
# Rscript 29_marker/section_29m07_signal_ranks.R

library(data.table)
setDTthreads(1L)
source("29_marker/whole_density.R")
out <- "29_marker/tables"
d <- fread(file.path(out,"marker_recovered.tsv.gz"),na.strings="NA")
weights <- fread(file.path(out,"marker_checked_calls_weights.tsv.gz"))
support <- fread(file.path(out,"marker_checked_calls_support.tsv"))
draws <- as.matrix(fread(file.path(out,"chromosome_draws.tsv.gz")))
stage <- match.arg(Sys.getenv("BAP1_MARKER_SET","initial"),c("initial","all"))
folder <- if (stage=="initial") out else "29_marker/extension"
dir.create(folder,showWarnings=FALSE)
prefix <- file.path(folder,paste0("marker_checked_",stage,"_"))

# 29m07.1  Follow one H3K27me3 measurement from counts to density ----
# Use the unmasked historical union for the denominator, not the
# retained bases of the separate coding analysis. Count fragments
# per million passing autosomal templates per kb of union length.
me3 <- whole_densities(d,"adult")
sample <- me3$meta$key[1L]
example <- d[M25_gene=="Reck"]
whole_counts <- fread("29_coding/tables/coding_adult_counts.tsv.gz")
n <- whole_counts[scope=="ref_raw" & mode=="map30" & id==example$id][[sample]]
density <- n*1e6/me3$meta$map30[1L]*(1000/example$gene_bp)
stopifnot(density==me3$rates$map30[example$id,sample])
cat(sample,example$M25_gene,n,"fragments in",example$gene_bp,"bp, density",density,"\n")

# 29m07.2  Rank after averaging within each genotype ----
# MAPQ30 and unique endpoints use different denominators. Ties use
# midranks across all measured autosomal regions, before adjustment.
# The optional branch adds H2AK119ub to both single and joint calls.
profiles <- list(adult=me3,ac=whole_densities(d,"ac"),me1=whole_densities(d,"me1"))
if (stage=="all") profiles$ub <- whole_densities(d,"ub")
density_table <- summarize_density(d,profiles)
measurements <- add_density(d,density_table,stage=="all")
print(density_table[id==example$id])
print(measurements[,.(n=.N,me3=mean(adult_mut_density),me3_rank=mean(adult_mut_rank),
                       ac=mean(ac_mut_density),ac_rank=mean(ac_mut_rank)),by=class])

# 29m07.3  Separate low, high and undetected from peak presence ----
# Reuse 29m05 weights and chromosome draws. The arithmetical mean
# gives each eligible span its arm weight regardless of physical length.
results <- marker_summary(measurements,weights,support,draws)
print(results$rates[first=="gain" & other=="other" & population=="all" & method=="raw" &
      measure %in% c("adult_mut_above75","adult_mut_below25","ac_mut_above75","ac_mut_below25"),
      .(measure,events_first,events_other,ratio,ratio_low,ratio_high)])
write_precise(density_table,paste0(prefix,"density.tsv.gz"))
write_precise(results$rates,paste0(prefix,"rates.tsv"))
write_precise(results$means,paste0(prefix,"means.tsv"))
write_precise(results$examples,paste0(prefix,"examples.tsv"))
saveRDS(profiles,file.path(folder,"whole_profiles.rds"))
cat("Saved",nrow(density_table),"genotype densities and ranks in",folder,"\n")
