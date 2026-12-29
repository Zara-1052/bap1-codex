# From research/R in mariner_env after 65c, 65c2 and replay_65_reports.py
# Rscript verification/rna/check_65_reports.R
source("verification/rna/histone_checks.R")
replay <- "verification/rna/iterations/65_reports"
checks <- list()
x <- read65("run_inventory.tsv")
y <- read65("run_inventory.tsv",original65)
x <- round65(x,c("down_over_sig","down_over_rows","up_over_rows"),4L)
checks$inventory <- compare_sheet(x[names(y)],y,"20 original report versions",atol=0,rtol=0)
text <- read65("text_numbers.tsv")
text <- round65(text,c("pct_up_of_rows","pct_down_of_rows","pct_down_of_sig","max_neglog10_fdr"),2)
text <- round65(text,c("down_over_up","median_abs_fold_sig"),3)
checks$text <- compare_sheet(text,read65("text_numbers.tsv",original65),"ratios and text counts",atol=0,rtol=0)
review <- read65("v_counts.tsv")
review <- round65(review,c("down_over_up","median_abs_fold_sig","mean_abs_fold_all"),3)
review$down_pct_regions <- round(review$down_pct_regions,2)
checks$review <- compare_sheet(review,read65("v_counts.tsv",review65),"17 review populations",key="table",atol=0,rtol=0)
reports <- readRDS(file.path(tables65,"reports.rds"))
for (label in names(reports)) {
  x <- reports[[label]]$data
  old <- read65(paste0(label,".tsv.gz"),replay)
  if ("Peak_Chr" %in% names(old)) {
    y <- data.frame(chr=old$Peak_Chr,start=old$Peak_Start,end=old$Peak_End,
           summit_chr=old$Summit_Chr,summit_start=old$Summit_Start,summit_end=old$Summit_End)
  } else y <- data.frame(chr=old$seqnames,start=old$start,end=old$end)
  conc <- grep("^Conc_",names(old))
  y <- data.frame(y,width=old$width,Conc=old$Conc,A=old[[conc[1]]],B=old[[conc[2]]],
                  Fold=old$Fold,significant=old$sig)
  checks[[label]] <- compare_sheet(x[names(y)],y,label,signed="Fold")
  checks[[paste0(label,"_p")]] <- compare_sheet(x[c("p","FDR")],data.frame(p=old$p.value,FDR=old$FDR),
         paste(label,"probabilities"),hits="FDR",atol=0,rtol=1e-8)
  stopifnot(identical(x$FDR==0,old$FDR==0),identical(x$p==0,old$p.value==0))
}
m <- read65("v_direction.tsv")
historical <- read65("v_direction.tsv",review65)
m <- round65(m,c("foldsign_vs_concdiff_headed","foldsign_vs_concAminusB_headerless","sign_agree_both_sig"),4)
m$r_fold <- round(m$r_fold,3)
checks$direction <- compare_sheet(m[names(historical)],historical,"cross-version signs",atol=0,rtol=0)
d <- read65("direction_pairs.tsv.gz")
d <- d[d$shift==0L,]
names(reports) <- read65("run_paths.tsv")$review
for (id in unique(d$window)) {
  a <- d[d$window==id,]
  b <- read65(paste0(id,"_pairs.tsv.gz"),replay)
  aa <- reports[[id]]$data
  bb <- reports[[unique(a$peak)]]$data
  key <- data.frame(a=aa$coordinate[a$window_row+1L],b=bb$coordinate[a$full_row+1L],kept=a$retained)
  old <- data.frame(a=with(b,interval_id(chr_a,start_a,end_a)),b=with(b,interval_id(chr_b,start_b,end_b)),kept=b$first)
  checks[[paste("pair",id)]] <- compare_sheet(key,old,paste("full overlap",id),key=c("a","b"),atol=0,rtol=0)
}
x <- read65("same_windows.tsv")
labels <- c(Conc="Conc",A="Conc_g1",B="Conc_g2",Fold="Fold")
lines <- with(x,sprintf("%s: max|diff|=%.3g median|diff|=%.3g r=%.4f",labels[field],maximum,median,r))
ref <- trimws(readLines(file.path(dpa65,"logs/same_consensus_pairs.log")))
checks$same <- compare_sheet(data.frame(line=lines),
    data.frame(line=grep("^(Conc|Fold)",ref,value=TRUE)),"window checks")
x <- subset(x,field=="Fold")
lines <- with(x,sprintf("FDR<0.05: %d vs %d; min FDR %.3g vs %.3g",first_sig,second_sig,first_q,second_q))
checks$same_calls <- compare_sheet(data.frame(line=lines),
      data.frame(line=grep("^FDR<",ref,value=TRUE)),"matched version FDRs")
write_checks(do.call(rbind,checks),"verification/rna/65_reports.tsv")
