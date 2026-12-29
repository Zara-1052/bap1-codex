# Rscript verification/external/check_88m1416.R
source("verification/external/mature_compare.R")
checks <- list()
direct <- load_mature("direct_windows")
weights <- load_mature("direct_weights")
tests <- read_parquet(file.path(kept,"verification.parquet"))
checks$direct <- compare_tables(direct,tests,"direct dyad slices",c("row","band","source"),
                       numeric_fields=setdiff(names(tests),c("row","chrom","band","source","n")),atol=2e-11)
checks$weights <- compare_tables(weights,read_parquet(file.path(kept,"verification_weights.parquet")),
               "earlier key and mass",c("row","assignment"))
prior_panel <- subset(load_mature("weights"),comparison=="raw_U",select=c(row,assignment,group,weight))
names(prior_panel)[3] <- "arm"
checks$joined <- compare_tables(weights,prior_panel,"raw weight sources",c("row","assignment"))
# Compare all earlier, independently sliced bands to the binary32
# calculation and the original 960 weighted means. The source uses
# 1e-5 points for the two summation orders.
cg <- load_mature("cg")
levels <- read_mature("direct_levels")
previous <- subset(read_tsv(file.path(prior,"cg_levels.tsv")),panel=="raw_U")
for (support in c("c1_depth5","c7_depth5")) {
  extra <- c("P7","P21",mature_cells[seq_len(if(support=="c1_depth5") 1L else 7L)])
  for (band in names(bands)) {
    a <- direct[direct$source==support & direct$band==band,]
    b <- cg[cg$coverage==support & cg$row %in% weights$row & cg[[paste0(band,"_n")]]>0,]
    key <- c("n",dna_columns,extra)
    v <- b[c("row",paste0(band,"_",key))]
    names(v) <- c("row",key)
    tag <- paste(support,band)
    checks[[tag]] <- compare_tables(a[names(v)],v,tag,"row",key[-1],atol=1e-5)
  }
  fields <- c("assignment","arm","band","P12_C","P12_M","adult_C","adult_M",extra)
  a <- levels[levels$source==support,fields]
  b <- previous[previous$support==support,fields]
  checks[[support]] <- compare_tables(a,b,paste(support,"independent means"),fields[1:3],fields[-(1:3)],atol=1e-5)
}
checks$windows <- compare_tables(load_mature("figure_windows"),read_parquet(file.path(prior,"figure_windows.parquet")),
            "expanded figure windows",c("row","band"),c(dna_columns,"P7","P21","Granule","weeks7a","weeks7b","weeks79a","weeks79b"),2e-11)
checks$applied <- compare_tables(load_mature("figure_weights"),read_parquet(file.path(prior,"figure_weights.parquet")),
            "normalized raw weights",c("row","assignment"),"applied",2e-15)
key <- c("assignment","arm","band")
checks$levels <- measure_test("extended_levels",key)
checks$sums <- measure_test("extended_sums",c(key,"chrom"))
checks$exposure <- measure_test("extended_ub",c("arm","assignment"))
checks$range <- measure_test("extended_bounds","profile")
checks$effects <- measure_test("extended_changes",c("term","metric"))
checks$display <- measure_test("figure_values",c("profile","metric"))
checks$samples <- measure_test("figure_samples",c("profile","pool"))
# Each original display records the same numbers but different
# maxima and individual symbol spacing.
for (f in c("figure_values.tsv","extended_changes.tsv","figure_samples.tsv")) {
  x <- file.path(replayed,"audit/older/results",f)
  stopifnot(tools::md5sum(x)[[1]]==tools::md5sum(file.path(prior,f))[[1]])
}
cat(nrow(direct),"measured bands compared before filtering,",nrow(weights),"raw weights.\n")
save_comparison(do.call(rbind,checks),"verification/external/88m1416.tsv")
