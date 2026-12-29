# Rscript verification/external/check_56fl0104.R
source("56_flanks/flank_inputs.R")
source("verification/external/direction_checks.R")
stage <- "flank_basis"
panel <- paired_panel()
checks <- list()
identities <- lapply(flank_studies,function(name) {
  input <- read_flanks(name)
  data <- input$support[flank_tags]
  data$split <- as.integer(data$split)
  previous <- read_tsv("verification/external/iterations/56/flank_first/flank_basis_support.tsv.gz")
  original_mass <- vapply(input$histograms,function(z) sum(z[,2:3]),0.)
  stopifnot(all(original_mass==previous$discordant[previous$dataset==name]))
  data$size <- lengths(input$sites)
  data$sha <- vapply(input$sites,function(i) direction_hash(i-1L,panel$code[i]),"")
  data
})
prior <- read_tsv(file.path(direction_checks,stage,"sites.tsv"))
checks$members <- compare_tables(do.call(rbind,identities),prior,"flank membership and word",flank_tags)
# Preserve the first run's high precision reductions. The source
# used double precision by sign in chromosome-major then word order.
before <- read_tsv("verification/external/iterations/56/flank_first/flank_basis_support.tsv.gz")
after <- read_tsv(file.path(flank_tables,"flank_basis_support.tsv.gz"))
historical <- read_parquet(file.path(direction_checks,stage,"flank_basis_support.parquet"))
historical$split <- as.integer(historical$split)
key <- function(d) do.call(paste,d[flank_tags])
j <- match(key(before),key(historical))
stopifnot(!anyNA(j),identical(key(before),key(after)))
totals <- data.frame(before[flank_tags],initial=before$discordant,by_sign=after$discordant,source=historical$discordant[j])
totals$initial_difference <- totals$initial-totals$source
totals$new_difference <- totals$by_sign-totals$source
print(totals[abs(totals$initial_difference)>1e-8,])
write_precise(totals,"verification/external/56fl01_order.tsv")
# At most 660744 unit contributions to each mass sum. Allow 1e-8
# absolute in totals. Means should agree within 1e-10. All counts
# and all omissions exact. Treat empty exception files separately.
checks$support <- direction_file("flank_basis_support",stage,flank_tags,1e-8,
                       exact=c("sites","min_chr_omission"),folder=flank_tables)
means <- checks$support$field %in% c("mean_t","strand_depth")
stopifnot(all(checks$support$max_abs[means]<1e-10))
missing <- "flank_basis_missing.tsv"
a <- read_tsv(file.path(flank_tables,missing))
b <- read_tsv(file.path(original_direction,missing))
checks$exceptions <- compare_tables(a,b,"unsupported flank fits")
# The source uses 1e-7 against weighted least squares and 1e-6
# against a GLM. The same Newton stopping rule permits a tighter
# common absolute tolerance of 1e-8 in points or log2 odds.
checks$samples <- direction_file("flank_basis_samples",stage,flank_tags,1e-8,folder=flank_tables)
checks$estimates <- direction_file("flank_basis",stage,flank_keys,1e-8,exact="index",
                   signed=c("value","lo","hi","split_low","split_high"),folder=flank_tables)
rows <- read_tsv(file.path(flank_tables,"flank_basis.tsv.gz"))
x <- readRDS(file.path(flank_tables,"flank_basis_jackknife.rds"))
y <- read_npz(file.path(original_direction,"flank_basis_jackknife.npz"))$effects
stopifnot(identical(dim(x),dim(y)),all(rows$index==seq_len(nrow(x))-1L),all(sign(x)==sign(y)))
colnames(y) <- colnames(x)
checks$deletions <- compare_tables(data.frame(rows[flank_keys],x),data.frame(rows[flank_keys],y),
                              "averaged flank omissions",flank_keys,colnames(x),1e-8)
save_comparison(do.call(rbind,checks),"verification/external/56fl0104.tsv")
