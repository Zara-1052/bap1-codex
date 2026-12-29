# Rscript verification/external/check_87t1216.R
source("verification/external/timing_compare.R")
tests <- list()
draws <- load_history("compression_draws")
digest <- read_tsv(file.path(resampled,"draws.tsv"))
historical <- digest[endsWith(digest$series,"_compression"),]
tests$indices <- compare_tables(ac_table("compression_hashes"),historical,"compression draw IDs")
for (k in names(draws)) {
  captured <- read_npy(file.path(resampled,paste0(k,"_compression.npy")))
  tests[[k]] <- compare_tables(data.frame(kappa=c(draws[[k]])),data.frame(kappa=c(captured)),
                                 k,numeric_fields="kappa",atol=2e-12)
}
tests$compression <- compare_timing("compression",resampled,first,"estimator")
specs <- list(frank_effects="contrast",frank_library_values="sample",flank_effects="contrast",
              history_effects=c("est","arm","contrast"),kappa="series",kappa_loo=c("series","dropped"),
              history_jackknife=c("dropped","arm"),
              history_jackknife_summary=c("arm","term","most_influential"),
              kappa_background_sweep="lam",territory_density="sample")
for (name in names(specs)) {
  tests[[name]] <- compare_timing(name,audited,last,specs[[name]],digits=if (name=="territory_density") 4L else 5L)
}
block <- ac_table("block_drops")
tests$blocks <- compare_tables(data.frame(contrast=as.vector(as.matrix(block[,3:5]))),
              data.frame(contrast=as.vector(read_npy(file.path(audited,"blocks.npy")))),
              "all block omits",numeric_fields="contrast",atol=2e-12)
regions <- ac_table("omitted_regions")
vcre <- readLines(file.path(audit,"verify/logs/vcre.log"))
stopifnot(grepl("weighted sites in Cre regions .+: 0 ",vcre[2]),
          all(regions[2,2:6]==0),grepl(paste("weight:",regions$n_excluded[3]),vcre[7]))
for (i in 1:4) stopifnot(endsWith(vcre[i+2],sprintf("P12 %.3f adult %.3f",regions$P12[i],regions$adult[i])))

# The second version survives only in the printed log. Test all
# 21 fractions and all 5 z intervals, at the logged decimal precision.
logs <- file.path(audit,"verify/logs")
v2 <- readLines(file.path(logs,"vestimate_run2_superseded.log"))
v3 <- readLines(file.path(logs,"vestimate.log"))
tab <- function(pattern,n) {
  j <- grep(pattern,v2)
  stopifnot(length(j)==1)
  read.table(text=v2[j+seq_len(n+1L)],header=TRUE,check.names=FALSE)
}
old <- tab("Z sweep$",21)
stopifnot(all(old$valid %in% c("True","False")))
old$valid <- as.logical(old$valid)
k <- tab("Z kappa$",5)
a <- ac_table("kappa")
a$diff_lo <- a$z_lo
a$diff_hi <- a$z_hi
tests$old <- compare_tables(ac_table("full_length_sweep"),old,"superseded uniform sweep",keys="lam",
                      numeric_fields=setdiff(names(old),c("lam","valid")),atol=.0005+1e-13)
tests$z <- compare_tables(a[names(k)],k,"superseded z intervals",keys="series",
                       numeric_fields=setdiff(names(k),"series"),atol=.0005+1e-13)
flank <- ac_table("flank_density")
for (j in 1:2) {
  log <- if(j==1) v3 else v2
  s <- grep("far-flank per 1001 bp",log,value=TRUE)
  stopifnot(length(s)==1)
  for (i in seq_len(nrow(flank))) {
    needle <- paste0("'",flank$sample[i],"': np.float64(")
    value <- as.numeric(sub("[)].*$","",strsplit(s,needle,fixed=TRUE)[[1]][2]))
    stopifnot(round(flank[i,j+1],2)==value)
  }
}
limits <- ac_table("background_limits")
idx <- which.min(limits$cap)
stopifnot(limits$sample[idx]=="H3K27acLateCtrl2",limits$where[idx]=="far_early",round(limits$cap[idx],3)==.522)
# The archive says 1 residual df. Its own fits show 2.
text <- readLines(file.path(audit,"README.md"))
stopifnot(any(grepl("df = 1 remains",text,fixed=TRUE)))
dates <- ac_table("collection_wording")
loo <- read_tsv(file.path(first,"estimates/leave_one_out.tsv"))
model <- subset(loo,kind=="collection" & estimator=="RoM" & adjust=="collection" & term=="P12" &
                  analysis=="frank_late_early" & dropped %in% dates$dropped)
stopifnot(nrow(model)==2L,all(model$df==2),all(dates$residual_df==model$df),
          all(dates$crosses_zero==(model$lo<=0)),all(dates$hypothetical_lo<0))
# Independently refit the original and complete-pair P12 estimates
# using lm and the archived library ratios rather than a cross-product.
h <- read_tsv(file.path(first,"counts/check_p12_second_extraction.tsv"))
s <- read_tsv(file.path(first,"counts/libraries.tsv"))
s <- s[match(h$sample,s$sample),]
z <- lapply(c("half","full"),function(key) {
  fit <- lm(h[[paste0("late_early_log2_",key)]]~gt+factor(collection),s)
  ci <- confint(fit,"gtmut")
  data.frame(pairs=key,delta=coef(fit)["gtmut"],se=summary(fit)$coef["gtmut",2],
             df=df.residual(fit),lo=ci[1],hi=ci[2])
})
paired <- ac_table("half_pair_effects")
tests$pairs <- compare_tables(paired[1:6],do.call(rbind,z),"half pairs to full",keys="pairs",
                                numeric_fields=c("delta","se","lo","hi"),atol=2e-13)
cat("Original wording and both fitted dates checked. All flank ratios and masks matched.\n")
save_comparison(do.call(rbind,tests),"verification/external/87t1216.tsv")
