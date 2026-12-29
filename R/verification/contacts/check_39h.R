# Compare original opportunities and every observed, distance-only and
# conditional count in every 25 kb map. Relative 1e-9 plus 2e-8 absolute
# covers FFT cancellation near zero. Count and iteration fields are exact.
source("verification/contacts/compare.R")
out <- "39_contact_reviews/tables"
folder <- file.path(out, "panel_blocks")
review <- "../reviews/synthesis_contacts"
ids <- fread("37_nuclear/tables/lab25_sources.tsv")$sample
selected <- strsplit(Sys.getenv("HIC_PANEL_MAPS",""),",",fixed = TRUE)[[1]]
if (length(selected)) ids <- selected
tests <- list()
for (sample in ids) {
    a <- paste0(sample, "_blocks.tsv.gz")
    b <- paste0(sample, "_fits.tsv")
    c <- paste0(sample, "_verify.tsv")
    x <- fread(file.path(folder,a))
    y <- fread(file.path(review,"data",a))
    tests[[a]] <- check_columns(x, y, a, exact = c("n_pairs","universe_n_pairs"),
                                  tolerance = 2e-8, relative = 1e-9)
    tests[[paste0(sample,"raw")]] <- check_columns(x[scheme == "raw"],y[scheme == "raw"],paste(sample,"raw"),
                                             fields = c("observed","universe_observed"))
    actual <- fread(file.path(folder,b))
    stopifnot(max(actual$worst) < 2e-6, max(actual$total_error) < 1e-7)
    tests[[b]] <- check_columns(actual, fread(file.path(review,"checks",b)), b, tolerance = 1e-10,
                  relative = 1e-10,exact = c("nonzero_diagonals","nonzero_margins","iters"))
    summary <- fread(file.path(folder,c))
    tests[[c]] <- check_columns(summary, fread(file.path(review,"checks",c)), c,
                fields = names(summary), tolerance = 1e-10, exact = c("nnz","count","cis","fits","iter_max"))
}
first <- fread(file.path(out,"early_limit.tsv"))
known <- fread(file.path(out,"known_margins.tsv"))
trans <- fread(file.path(out,"known_trans.tsv"))
logged <- readLines(file.path(review,"logs/pair_model.log"))
line <- grep("^ArithmeticError: Margin mismatch after 500",logged,value = TRUE)
values <- as.numeric(strsplit(sub(".*max ","",line),", L1 ",fixed = TRUE)[[1]])
error <- first[failed == TRUE, error][1]
measured <- as.numeric(strsplit(sub(".*max ","",error),", L1 ",fixed = TRUE)[[1]])
tests$early <- check_columns(list(measured = measured),list(measured = values), "early update limit", tolerance = 1e-12)
stopifnot(nrow(known) == 9L, nrow(trans) == 15L, max(known$worst) <= 1e-8, max(trans$gap) < 1e-8)
write_comparisons(tests,paste0("39h",Sys.getenv("CHECK_SUFFIX"),".tsv"))
