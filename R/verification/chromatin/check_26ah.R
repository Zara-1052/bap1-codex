# verification/chromatin/check_26ah.R
# The new plot uses 26ag's checked coordinates. Verify zero omissions,
# point IDs, the highlighted source bins, signs and the nine published
# concentration and agreement fields at 1e-12 absolute precision.
# Working directory: research/R
# Rscript verification/chromatin/check_26ah.R

source("verification/chromatin/compare_tables.R")
table <- "26_igg/tables"
reference <- "../reviews/opus_audit/igg_new/verify/results"
data <- fread(file.path(table,"plots/quiet_points.tsv.gz"),na.strings="NA")
labels <- fread(file.path(table,"plots/quiet_correlations.tsv"))
positions <- fread(file.path(table,"matched/quiet_inputs.tsv.gz"))
reported <- fread(file.path(reference,"mb_shape_masked.tsv"))
a <- reported[variant=="quiet_all"]
b <- reported[variant=="quiet_minus_bl_cre"]
check <- data[,.(n=.N,sd_x=sd(x),sd_y=sd(y),r=cor(x,y),x_min=min(x),x_max=max(x)),by=panel]
stopifnot(!anyDuplicated(data,by=c("panel","chrom","mb")),nrow(data)==3L*a$n,
          all(abs(check$r-labels$r)<1e-12),all(abs(labels$r-c(a$r_igg1_igg2,b$r_igg1_igg2,b$r_mean_vs_map))<1e-12),
          all(abs(check$sd_x[1:2]-c(a$sd_l1,b$sd_l1))<1e-12),
          all(abs(check$sd_y[1:2]-c(a$sd_l2,b$sd_l2))<1e-12))
for (name in c("A","B","C")) {
  df <- positions[variant==if(name=="A") "quiet_all" else "quiet_minus_bl_cre"]
  x <- if(name=="C")log2((df$igg1_enr+df$igg2_enr)/2) else log2(df$igg1_enr)
  y <- if(name=="C")df$ubmap else log2(df$igg2_enr)
  expected <- data.table(chrom=df$chrom,mb=df$mb,x,y)
  compare_tables(paste0("26ah_",name),data[panel==name,.(chrom,mb,x,y)],expected,
                 c("chrom","mb"),c("x","y"),1e-12,thresholds=list(x=0,y=0))
}
highlight <- data[!is.na(label)]
stopifnot(nrow(highlight)==6L,all(highlight[, .N,by=panel]$N==2L),
          all((highlight$chrom=="chr5" & highlight$mb==62L) | (highlight$chrom=="chr8" & highlight$mb==75L)))
print(check)
cat("All 7029 display positions and six highlighted records checked.\n")
