# Rscript verification/external/check_70efg.R
# Exact decisions and n. Use 1e-12 absolute for ranks and proportions
# after the original decimal handoffs, 1e-10 in percent for plot values.
source("verification/core/compare.R")
source("shared/formats.R")
source("shared/precision.R")
source("shared/intervals.R")
old <- "../investigations/tet_reference"
tables <- "70_purkinje/tables"
data.table::setDTthreads(1L)
checks <- list()
for (name in c("floor","coverage")) {
  path <- paste0(name,".tsv")
  numeric <- if (name=="floor") c("med_diff","med_rel","rho_abs","rho_rel") else c("m","h","h_one","at_vertex")
  checks[[name]] <- compare_tables(file.path(tables,path),file.path(old,"results",path),name,
                   if (name=="floor") c("scope","spec") else "age",numeric,1e-12)
}
line <- grep("WT_scaled_to_TKO_density",readLines(file.path(old,"logs/floor.log")),value=TRUE)
first <- read_tsv(file.path(tables,"first_floor.tsv"))
expected <- read.table(text=line,col.names=names(first))
checks$earlier <- compare_tables(first,expected,"early diagnostic",NULL,c("med_diff","med_rel","rho_abs","rho_rel"),5.01e-7)
totals <- read_tsv(file.path(tables,"floor_counts.tsv"))
stopifnot(all(totals$positive_H==c(14077,13674)),all(totals$relative_minus_one==c(14292,13862)),
    all(totals$positive_H_below_floor==c(14076,13674)),all(totals$wt_positive_H==c(5602,5233)))

# Directly reassemble the newly added common-position perturbation
# from the original strand arrays. Include all genes, not only matched ones.
cache <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/tet_reference")
genes <- read_tsv(file.path(old,"historical/tet_ko_gene_signal.tsv"))
candidate <- read_tsv(file.path(tables,"common_body.tsv.gz"))
all_checks <- list()
for (chr in paste0("chr",1:19)) {
  g <- genes[genes$chr==chr,c("gene","chr","start","end")]
  data <- read_npz(file.path(cache,paste0(chr,".npz")))
  same <- is.finite(data$raw[,,3,1]) & is.finite(data$raw[,,4,1])
  both <- rowSums(same)==2L
  forms <- list(wt_m=c(3,1),wt_h=c(3,2),ko_m=c(4,1),ko_h=c(4,2))
  for (rule in c("shared_strands","both_strands")) {
    # Sum the two orientations separately by locating the plus C for
    # each, then shift the interval by one base for the reverse call.
    total <- data.frame(n=integer(nrow(g)),wt_m=0,wt_h=0,ko_m=0,ko_h=0)
    for (strand in 1:2) {
      valid <- if (rule=="both_strands") both else same[,strand]
      pos <- data$p[valid]
      bounds <- site_bounds(pos,g$start-strand,g$end-strand+1L)
      total$n <- total$n+bounds$n
      for (field in names(forms)) {
        spec <- forms[[field]]
        values <- pmax(0,data$raw[valid,strand,spec[1],spec[2]])
        total[[field]] <- total[[field]]+site_sum(values,bounds)
      }
    }
    y <- data.frame(g,rule,total)
    x <- candidate[candidate$chr==chr & candidate$rule==rule,names(y)]
    # Float additions of tens of thousands of base values may differ
    # by order between the split-strand check and one coordinate pass.
    id <- paste(chr,rule)
    all_checks[[id]] <- compare_tables(x,y,id,"gene",names(forms),1e-8)
  }
  cat(chr,nrow(g),"genes independently summed\n")
  rm(data)
  invisible(gc())
}
save_comparison(do.call(rbind,all_checks),"verification/external/70f_sums.tsv")
# The density figure uses the matched autosomal table before applying
# eligibility to the per-gene ratio. Verify the exact plotted subsets.
g <- read_tsv(file.path(old,"results/legacy_remade.tsv.gz"))
use <- read_tsv(file.path(old,"historical/tet_ko_comparison_matched_genes.tsv"))
g <- g[g$gene %in% use$gene, ]
curves <- read_tsv(file.path(tables,"coverage_plot_curves.tsv"))
for (group in c("Control","Tet triple KO")) {
  raw <- if (group=="Control") g$re_mc_wt+g$re_hmc_wt else g$re_mc_ko+g$re_hmc_ko
  xy <- curves[curves$group==group,c("amount","cumulative")]
  target <- data.frame(amount=100*sort(raw),cumulative=100*seq_len(nrow(g))/nrow(g))
  checks[[group]] <- compare_tables(xy,target,group,NULL,names(target),1e-10)
  stopifnot(sum(xy$amount<1)==sum(raw<.01))
}
bars <- read_tsv(file.path(tables,"coverage_plot_bars.tsv"))
ref <- read_tsv(file.path(old,"results/floor.tsv"))
rows <- match(bars$spec,ref$spec[ref$scope=="autosomes_exact"])
check <- ref$med_diff[ref$scope=="autosomes_exact"][rows]
stopifnot(max(abs(bars$change-100*check))<1e-10,identical(bars$spec,
            c("ratio_columns","WT_scaled_to_TKO_density","without_floor")))
save_comparison(do.call(rbind,checks),"verification/external/70eg.tsv")
