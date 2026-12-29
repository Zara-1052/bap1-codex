# Rscript verification/external/check_50f.R
# Match plotting quantities from the original assay_qc tables. Exclude
# identically empty marker rows. Require exact positions and groups,
# 1e-11 absolute for relative coverage, means and fitted line endpoints.
source("verification/core/compare.R")
source("shared/decimal_input.R")
out <- Sys.getenv("BAP1_CONTROL_TABLES","50_assay_controls/tables")
original <- "../investigations/assay_qc"
read <- function(file) read_tsv(file.path(original,file))
plot <- readRDS(file.path(out,"spike_plot.rds"))
checked <- list()
a <- subset(read("puc19_cg.tsv.gz"),release=="current")
calls <- aggregate(mc~condition+puc19_pos0,a,sum)
calls <- calls[calls$mc>0,]
calls$genotype <- ifelse(calls$condition=="control","ctrl","mut")
calls$calls <- calls$mc
checked$a <- compare_tables(plot$calls,calls[names(plot$calls)],"calls",c("genotype","puc19_pos0"))
z <- subset(read("puc19_reads.tsv.gz"),release=="current" & junction)
z <- z[order(z$start,z$end,method="radix"),]
z$left <- z$start-z$left_clip
z$right <- z$end+z$right_clip
z$rank <- seq_len(nrow(z))
checked$b <- compare_tables(plot$junctions,z,"read_intervals")
y <- read("em_control_calls.tsv.gz")
means <- aggregate(cbind(relative_coverage,freqC)~genotype+pos0,y,mean)
names(means)[3:4] <- c("relative_depth","rate")
means$pools <- 4
checked$cd <- compare_tables(plot$em,means,"strand_means",c("genotype","pos0"),c("relative_depth","rate"),1e-11)
x <- read("em_mask_samples.tsv")
x$x <- match(x$mask,c("full","remove_dyads","pad_10"))+ifelse(x$genotype=="ctrl",-.057,.057)
x <- x[is.finite(x$x),]
checked$e <- compare_tables(plot$em_samples,x,"EM_series",c("sample","mask"),
                            c("x","rate_pct","mean_site_pct"),1e-11)
data <- subset(read("puc19_samples.tsv"),release=="current")
data$genotype <- ifelse(grepl("ctrl",data$sample_id),"ctrl","mut")
data$x <- match(data$filter,c("all_sites","exclude_junctions","mask_72bp"))+ifelse(data$genotype=="ctrl",-.057,.057)
checked$f <- compare_tables(plot$evo_samples,data[is.finite(data$x),],"evoC_series",c("sample_id","filter"),
             c("x","mc_pct","hmc_pct","modc_pct","chg_pct","chh_pct"),1e-11)
other <- read_tsv("../investigations/noncg/results/puc19_summary.tsv")
check <- aggregate(cbind(positive=as.integer(junction20>0),pairs=junction20,distinct=junction20_unique,
                          total=rep(1,nrow(other)))~genotype+assay,other,sum)
checked$independent <- compare_tables(plot$support,check,"independent",c("genotype","assay"))
original_reg <- subset(read("regression.tsv"),omitted=="none" & filter %in% c("all_sites","exclude_junctions"))
plot <- readRDS(file.path(out,"regression_plot.rds"))
dqs <- read_tsv("../manifests/evoc_samples.tsv")
data$error_pct <- ifelse(data$filter=="all_sites",
            100*(1-dqs$dqs_puc19_modc_specificity[match(data$sample_id,dqs$sample_id)]),data$modc_pct)
data <- data[data$filter %in% c("all_sites","exclude_junctions"),]
points <- do.call(rbind,lapply(c("chg","chh"),function(k) data.frame(data,context=k,percent=data[[paste0(k,"_pct")]])))
points <- points[c("sample_id","context","filter","genotype","error_pct","percent")]
checked$points <- compare_tables(plot$points[names(points)],points,"points",c("sample_id","filter","context"),
                                c("error_pct","percent"),1e-11)
lines <- original_reg
lines$low <- vapply(lines$filter,function(f) min(data$error_pct[data$filter==f]),0)
lines$high <- vapply(lines$filter,function(f) max(data$error_pct[data$filter==f]),0)
lines$y <- lines$intercept+lines$slope*lines$low
lines$yend <- lines$intercept+lines$slope*lines$high
lines$corr2 <- lines$r2
checked$lines <- compare_tables(plot$lines,lines,"line_endpoints",c("filter","context"),
          setdiff(names(lines),c("filter","context","n","omitted")),1e-11)
save_comparison(do.call(rbind,checked),Sys.getenv("BAP1_PLOT_CHECK","verification/external/50f.tsv"))
