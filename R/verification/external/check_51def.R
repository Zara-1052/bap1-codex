# Rscript verification/external/check_51def.R
# Same-site products are normalized after chromosome reduction.
# Require identical denominators, pair labels and direction signs.
# Use the source's absolute identity tolerance (1e-8) on odds
# and differences plus one last displayed digit for rounded exports.
source("verification/core/compare.R")
ref <- "../investigations/dyads/results"
tables <- "51_dyads/tables"
files <- c("share_estimands","share_dyads","share_library_pairs","odds","odds_windows",
           "odds_transfer","odds_pairs","state_transfer","state_ratios","state_pairs")
results <- list()
for (name in files) {
  file <- paste0(name,".tsv",if (name=="share_library_pairs") ".gz" else "")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  id <- intersect(c("panel","window","series","contrast","weight","first","second","test","train","stage",
                  "model","position","control","training_flank_batch"),names(x))
  stopifnot(!anyDuplicated(x[id]),!anyDuplicated(y[id]))
  exact <- c(id,"n","n_site","n_input","n_core","n_flank","matched","same_sex","same_batch","pair_n","n_positive")
  fields <- setdiff(names(y),exact)
  results[[name]] <- compare_tables(x,y,name,id,fields,1e-8,if (startsWith(name,"share")) 1e-9 else 1e-10)
  signs <- function(z) data.frame(z[id],sign(z[fields]))
  results[[paste0(name,"_signs")]] <- compare_tables(signs(x),signs(y),paste0(name,"_signs"),id)
}
save_comparison(do.call(rbind,results),"verification/external/51def.tsv")
