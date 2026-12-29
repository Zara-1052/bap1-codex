# From research/R   Rscript verification/rna/check_65mwritten.R
# Check numerical claims against the measured population named in each
# account, then test the alternative labels where they conflict.
source("verification/rna/meth_context_checks.R")
source("verification/rna/printed_claims.R")
r <- read4("context_summary.tsv")
q <- read4("report_coverage.tsv")
counts <- read4("context_calls.tsv")
data <- list()
claim <- function(name,values,printed,count=FALSE) {
  data[[name]] <<- printed_claim(name,values,printed,count)
}
rows <- c(annotated_auto="20593 32960 29014 20593 15539 20593",tested_auto="20109 31668 28246 19614 8724 13591",
  tested_X="869 904 843 801 183 574",tested_Y="13 9 5 2 3 0",cpgs_auto="8267872 698722 499589 222465 98834 74201",
  median_cpgs="167 21 17 10 8 4",median_width_bp="18366 2000 2000 1000 556 400",
  median_cpg_depth="19.6 18.2 19.7 18.1 11.9 14.4",median_calls_per_feature="25588 3160 2589 1467 755 505",
  ctrl_mc_pct="71.6 41.3 72.4 37.3 0.0 10.6",ctrl_hmc_pct="10.3 12.3 11.4 7.1 0.0 1.4",
  lab_mc_sig_allchrom="10789 9842 6924 1692 442 192",lab_mc_sig_X="252 124 84 21 18 6",
  lab_mc_sig_auto="10568 9753 6875 1681 423 187",lab_mc_pct_auto="52.6 30.8 24.3 8.6 4.8 1.4",
  edgeR_mc_sig_auto="8366 6185 5331 903 164 95",edgeR_mc_pct_auto="41.6 19.5 18.9 4.6 1.9 0.7",
  asin_mc_sig_auto="8371 5710 4999 766 197 79",asin_mc_pct_auto="41.6 18.0 17.7 3.9 2.3 0.6",
  edgeR_mc_up_auto="6270 4291 4573 532 32 37",
  lab_hmc_sig_auto="11166 4275 4993 437 168 31",lab_hmc_pct_auto="55.5 13.5 17.7 2.2 1.9 0.2",
  edgeR_hmc_sig_auto="10458 2913 4238 253 52 19",edgeR_hmc_pct_auto="52.0 9.2 15.0 1.3 0.6 0.1",
  asin_hmc_sig_auto="10375 2697 3709 200 140 26",asin_hmc_pct_auto="51.6 8.5 13.1 1.0 1.6 0.2",
  mc_median_se_ratio="1.26 1.12 1.07 1.03 1.20 1.04",
  mc_absdelta_ge5_pct="8.4 21.5 21.2 17.2 6.9 17.0",mc_null_ge5_pct="0.75 2.7 2.9 7.7 3.0 13.0")
for (field in names(rows)) claim(field,setNames(r[[field]],r$context),rows[field])
claim("5 pp excess",setNames(r$mc_absdelta_ge5_pct-r$mc_null_ge5_pct,r$context),"7.6 18.8 18.3 9.5 3.9 4.1")
claim("two SE-based separations",c(r$mc_median_mde_binom_pp_a001[1:2],r$mc_median_mde_pool_pp_a001[1:2]),"2.3 6.5 3.6 10.5")
claim("site discrepancies",q$sites_differ,"62 7 4 4 2 2",TRUE)
claim("site match",100*(1-sum(q$sites_differ)/sum(q$total)),"99.96")
claim("name level calls",c(r$tested[1],r$lab_fig03a_mc_dedup_n[1],r$lab_mc_sig_allchrom[1],
                           r$lab_fig03a_mc_dedup_sig[1]),"20991 20969 10789 10775",TRUE)
dups <- subset(read4("duplicate_rows.tsv"),context %in% c("shores","shelves") & mark=="mc")
claim("duplicate calls all vs auto",c(dups$dup_extra_all_q,dups$dup_extra_auto_reBH),"144 72 144 74",TRUE)
claim("duplicate and overlapping rows",c(q$duplicates[2:3],q$all_overlap[2:3]),"993 464 3227 2310",TRUE)
share <- read4("three_context_share.tsv")
claim("gene shore shelf shares",share$share_pct[c(1,3,5,7)],"92.2 94.5 97.1 98.2")
claim("gene shore shelf numerator",share$genes_shores_shelves[c(1,3,5,7)],"27555 19882 20837 17609",TRUE)
claim("gene shore shelf denominator",share$total[c(1,3,5,7)],"29881 21044 21470 17933",TRUE)
expected <- read4("observed_expected.tsv")
for (kind in c("lab_call","pool_call")) {
  d <- expected[expected$outcome==kind & expected$model=="info+baseline" & expected$mark=="mc",]
  d <- d[match(contexts,d$context),]
  lab <- kind=="lab_call"
  claim(paste("expected",kind),d$expected,if(lab)"10707 9790 5057 3072 419 443" else "8173 6280 2936 2087 296 350")
  claim(paste("ratios",kind),d$o_over_e,if(lab)"0.99 1.00 1.36 0.55 1.01 0.42" else "1.02 0.91 1.70 0.37 0.67 0.23")
}
overlap <- read4("lab_overlap.tsv")
overlap <- overlap[order(match(overlap$mark,marks),match(overlap$context,contexts)),]
claim("overlap",c(overlap$tested_overlap_gene_pct[1:2],overlap$called_overlap_gene_pct[1:2],
                 overlap$called_in_samedir_called_gene_pct),"70.1 62.3 77.0 80.3 62.7 71.1 61.9 72.5")
claim("inside versus outside",unlist(overlap[1:2,c("callrate_in_called_gene","callrate_in_uncalled_gene_only",
      "callrate_outside_genes")]),"40.9 39.3 16.6 10.7 23.7 12.7")
z <- read4("report_deciles.tsv")
for (bin in c(5,7)) {
  d <- z[z$mark=="mc" & z$decile==bin,]
  d <- d[match(contexts[1:3],d$context),]
  claim(paste("lab decile",bin),d$lab_pct,if(bin==5) "21.4 30.0 25.3" else "21.7 36.6 30.5")
  for (field in c("pool_pct","edgeR_pct"))
    claim(paste("claimed edgeR decile",bin,"under",field),setNames(d[[field]],d$context),
      if(bin==5) "15.4 18.1 18.7" else "14.7 19.5 20.3")
}
claim("top decile as edgeR",z$edgeR_pct[z$context=="genes" & z$decile==9 & z$mark=="mc"],"54.6")
block <- read4("report_cre.tsv")
for (method in c("limma","edgeR")) {
  inside <- block[block$inside,]
  outside <- block[!block$inside,]
  claim(paste("Cre reported as edgeR under",method),c(inside[[method]][match(contexts[1:3],inside$context)],
       outside[[method]][match(contexts[1:3],outside$context)]),"73.6 34.9 33.7 41.5 18.0 17.6")
}
a <- subset(read4("island_tss_testability.tsv"),rule=="total")
claim("v5 coverage",c(a$annotated_auto_unique,a$untested,a$untested_with_passing_cpg),
       "15539 20581 6815 7000 15 12",TRUE)
claim("v5 site match",a$site_count_match_pct,"96.64 98.79")
claim("v5 island usage",c(a$ref_cpg_tested[1],a$used_cpg_tested[1],a$used_pct[1]),"602208 99160 16.5")
use <- subset(read4("cpg_use_by_context.tsv"),tested)
claim("classified coverage",setNames(use$used_pct[match(contexts,use$context)],contexts),
      "80.6 73.0 86.1 45.1 16.4 33.1")
verified <- read4("extract_genotype.tsv")
claim("v4b fractions",verified$G_pct,"41.54 51.47 18.34 8.68 17.94 13.35 3.91 1.00 2.27 1.64 0.58 0.19")
a <- read4("extract_orthogonal.tsv")
v <- subset(a,stat=="rms" & region=="autosomes")
claim("sex rank within 18",v$S_rank_among_18_genotype_orthogonal_splits,"5 13 3 11 4 17 14 16 1 7 8 5",TRUE)
claim("sex highest",sum(v$S_rank_among_S_and_4_interactions==1),"4",TRUE)
claim("gene RMS",unlist(v[1,c("S","null_min","null_max")]),"1.262 1.211 1.252")
p <- read4("pca_columns.tsv")
claim("lab 5mCG",unlist(p[1,c("PC1_variance","PC2_variance","r_genotype","r_sex")]),"42.64 11.82 0.99 -0.92")
claim("autosome 5mCG",unlist(p[9,c("PC1_variance","PC2_variance","r_sex")]),"44.06 11.38 0.01")
claim("lab 5hmCG",unlist(p[17,c("PC1_variance","PC2_variance","r_sex")]),"48.80 11.10 -0.95")
claim("loading share X",subset(read4("pca_loadings.tsv"),chr=="X" & pc==2)$loading_pct,"18.6 23.6")
cal <- read4("sex_calibration.tsv")
for (key in c("auto genes mc","auto genes hmc","auto shores mc","auto tss mc","auto cgi mc","X genes mc","X genes hmc")) {
  d <- cal[with(cal,paste(chrom_class,context,mark))==key,]
  numbers <- c(range(d$calls[d$tested=="S"]),range(d$calls[d$tested!="S"]))
  claim(paste("sex versus interactions",key),numbers,switch(key,
    "auto genes mc"="1 4 0 0","auto genes hmc"="0 0 0 2","auto shores mc"="2 2 0 0",
    "auto tss mc"="5 9 0 2","auto cgi mc"="42 45 4 12","X genes mc"="578 613 0 19",
    "X genes hmc"="660 662 0 3"),TRUE)
}
sex <- read4("cgi_sex_limma_hits.tsv")
claim("13 islands",c(nrow(sex),median(sex$mean_mc_pct),range(abs(sex$male_minus_female_pp))),"13 61.5 7 23")
g <- read4("go_summary.tsv")
claim("GO counts",g$calls,"2749 732 700 0 3334 0 3415 0 3498 0 0 1 2 0 6 0 0 0 2742 2749 731 0 3490",TRUE)
claim("GO genes",g$mapped[c(1,3,20)],"7117 6039 7118",TRUE)
claim("lab GO archive",sum(read4("report_go.tsv")$in_lab),"2709",TRUE)
save_claims(data,file.path(audit4,"65mwritten.tsv"))
