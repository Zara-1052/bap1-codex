# Rscript verification/dna/configurations.R
# Evaluate only the approved, read-only definitions in both configuration
# files. Never evaluate their startup, directory or patching commands.
suppressPackageStartupMessages(library(dplyr))
source("verification/core/compare.R")
path <- "06_reported_regions/historical/annotations"
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
mariner <- file.path(repos, "mariner_hi-c")
folders <- c(P12 = file.path(repos, "early-modality"),
             adult = file.path(mariner,"biomodal/downstream"))
hashes <- c(P12="73e09e7f568aaa0c658af20c7e53f679aaa83da54d0989ae9f65b382cbc4745e",
            adult="5ad293e9a42959e59d527eea497425d5426e1f2de4e3b03fc729da41810060ea")
fields <- c("DATA_PATHS","SAMPLES","Q_THRESHOLD","load_dmr_bed","dedup_by_gene","dedup_by_coordinates",
            "load_diffbind_flex","DIFFBIND_FILES","H3K36ME2_FILES","H3K36ME3_FILES")
oracle <- list()
actual <- readRDS(file.path(path,"gene_calls.rds"))
samples <- readRDS("01_measurements/tables/library_qc.rds")
key <- c(genes="dmr",cpg_islands="cpg_islands",cpg_shores="cpg_shores",cpg_shelves="cpg_shelves",
         promoters="promoters",tss_region="tss")
regional <- checks <- list()
for (age in names(folders)) {
  p <- file.path("../investigations/spatial/earlier", if (age == "P12") "early_config.R" else "adult_config.R")
  stopifnot(digest::digest(p, file = TRUE,algo = "sha256") == hashes[[age]])
  e <- new.env(parent = globalenv())
  e$BASE_DIR <- folders[[age]]
  e$REPO_ROOT <- mariner
  e$DOWNSTREAM_DIR <- folders[["adult"]]
  for (op in parse(file=p)) {
    if (is.call(op) && identical(op[[1]], as.name("<-")) && is.symbol(op[[2]]) &&
        as.character(op[[2]]) %in% fields) eval(op, e)
  }
  s <- e$SAMPLES
  z <- samples[match(s$sample_id, samples$sample_id), ]
  stopifnot(all(s$batch == z$batch), all(tolower(s$sex) == z$sex),
            all(tolower(s$condition) == z$condition), all(z$stage == age))
  for (kind in names(key)) for (mark in c("mc","hmc")) {
    name <- if (kind == "genes") paste0(mark,"_dmr") else paste0(key[kind],"_",mark)
    x <- e$load_dmr_bed(e$DATA_PATHS[[name]])
    if (kind == "genes") {
      v <- e$dedup_by_gene(x)
      checks[[paste(age,mark)]] <- compare_tables(actual[[paste0(age,"_",mark)]], as.data.frame(v),
           paste(age,mark), "gene")
    } else v <- if (age == "P12") e$dedup_by_coordinates(x, kind) else x
    regional[[paste(age,kind,mark)]] <- data.frame(age, kind, mark, raw = nrow(x), retained = nrow(v),
        called = sum(v$significant), percent = 100 * mean(v$significant),
        higher = sum(v$significant & v$direction == "Hypermethylated"),
        lower = sum(v$significant & v$direction == "Hypomethylated"))
  }
  oracle[[age]] <- e
}
checks$regions <- compare_tables(read_tsv(file.path(path, "regional_counts.tsv")), do.call(rbind,regional),
                                 "regions", c("age","kind","mark"))
e <- oracle$P12
paths <- c(e$DIFFBIND_FILES, list(k36me2 = e$H3K36ME2_FILES$master, k36me3 = e$H3K36ME3_FILES$master_annotated))
labels <- lapply(names(paths), function(mark) {
  x <- e$load_diffbind_flex(paths[[mark]],mark)
  data.frame(mark, n = nrow(x), up = sum(x$FDR < .05 & x$Fold > 0, na.rm = TRUE),
    down = sum(x$FDR < .05 & x$Fold < 0, na.rm = TRUE), no_position = sum(!complete.cases(x[c("Chr","Start","End")])))
})
checks$binding <- compare_tables(read_tsv(file.path(path,"diffbind_counts.tsv")), do.call(rbind,labels), "binding","mark")
save_comparison(do.call(rbind,checks), "verification/dna/configurations.tsv")

# Compare merge topology, order and heights on the actual stored matrices.
tables <- file.path(folders["adult"], "plots/visualizations/tables")
files <- file.path(tables,c("permutation_34_dmr_marks.rds","permutation_35_atac_loops.rds","permutation_36_domains.rds"))
stored <- c(list(cw_34 = readRDS(files[1])), readRDS(files[2]), readRDS(files[3]))
fresh <- readRDS(file.path(path,"cluster_trees.rds"))
cluster <- list()
for (name in names(stored)) for (dimension in c("row","column")) {
  x <- attr(stored[[name]],"matrix")
  old <- x[[if (dimension == "row") "FitRow" else "FitCol"]]
  fit <- fresh[[paste(name,dimension)]]
  cluster[[paste(name,dimension)]] <- data.frame(name,dimension,method = fit$method, n = length(fit$order),
      order_changes = sum(fit$order != old$order), merge_changes = sum(fit$merge != old$merge),
      max_height = max(abs(fit$height - old$height)))
}
values <- do.call(rbind,cluster)
print(values)
data.table::fwrite(values,"verification/dna/clustering.tsv",sep = "\t")
stopifnot(all(values$order_changes == 0),all(values$merge_changes == 0),all(values$max_height < 1e-12))
