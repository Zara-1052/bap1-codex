# From research/R after replay_62_integrated.py   Rscript verification/rna/check_62strand_order.R
source("verification/rna/integrated_checks.R")
source("62_mixture_critique/strand_arithmetic.R")
profiles <- ordered_preferences()
npz <- read_npz(file.path(work,"retained/sequence/profiles.npz"))
exact <- npz$profiles[9,,c(1:3,7)]-npz$profiles[10,,c(1:3,7)]
stopifnot(identical(rownames(profiles),as.character(npz$words)),all(profiles==exact))
panel <- evoc_panel()
x <- strand_design(panel)
y <- ordered_design(panel,profiles)
stopifnot(all(y==model_reference$design),identical(x,readRDS("57_em/tables/design.rds")))
direct <- read.delim("53_sequence/tables/oriented.tsv")
ties <- list()
for (field in strand_terms[-1]) {
  shifted <- startsWith(field,"shift_")
  code <- if (shifted) panel$shift else panel$code
  use <- which(sign(x[,field])!=sign(y[,field]))
  if (!length(use)) next
  i <- code[use]+1L
  opposite <- npz$complement[i]+1L
  source <- sub("^shift_","",field)
  ties[[field]] <- data.frame(site=use,chrom=panel$chrom[use],pos0=panel$pos0[use],field,
      word=direct$context[i],reverse=direct$context[opposite],
      activity=direct[[source]][i],opposite_activity=direct[[source]][opposite],
      ordinary=x[use,field],ordered=y[use,field],
      background=panel$background[use],target=panel$tail[use])
}
records <- do.call(rbind,ties)
write_precise(records,file.path(products,"62t_design_signs.tsv.gz"))
print(table(records$field,records$ordinary==0))
stopifnot(all(records$activity==records$opposite_activity),all(records$ordinary==0),
          max(abs(x-y))<=1e-12)
# The power of the original sign check is retained for all entries
# after restoring arithmetic order. The original failure stays on disk.
checks <- list(check_matrix("all contexts",profiles,exact,tol=0),
               check_matrix("design",y,tol=0))
check_matrices(checks,"62t_design_order.tsv")
