# 27_esc/section_27i_calibration.R
# Is a measured change in library composition also a calibrated change?
# Unit: one library, or its paired mutant/control comparison in 50 kb bins.
# Inputs: 27a EV roles, 27g counts, 27e blocks and per-fragment records.
# Outputs: tables/calibration with three normalizations, direct 50 kb
# counts, peak-subset changes, ranks and replicate agreement.
# Optional results after 27x1 go to tables/thirteen with BAP1_CONWAY_COVERAGE=13.
# Working directory: research/R
# Rscript 27_esc/section_27i_calibration.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("27_esc/esc_panels.R")
# The reported series used 14 profiles. The 27x1 contingency has
# 13 measured profiles, of which 12 belong to complete pairs.
coverage <- as.integer(Sys.getenv("BAP1_CONWAY_COVERAGE", "14"))
stopifnot(coverage %in% c(13L, 14L))
root <- if (coverage == 13L) "27_esc/tables/thirteen" else "27_esc/tables"
metadata <- file.path(root, "calibration/ev_metadata.rds")
out <- file.path(root,"calibration")
dir.create(out,showWarnings=FALSE)
roster <- fread(file.path(root,"sources/empty_vector.tsv"))
totals <- fread(file.path(root,"counts/conway_ev_qc.tsv"))
phase <- "EV"
assays <- c("ub","tri","di","ac","input","ac_input")
scales <- c("cpm","dm","rx")

# 27i.1  Use all accepted mouse contigs for the input ratio ----
# ChIP-Rx gives each count a weight proportional to the fly fraction in
# its input and inversely proportional to the IP's fly count. A single
# input per condition is shared by the independent mark measurements.
sample <- roster[,.(gsm,cell,mark,origin,rep,input_gsm,run_accession,title,test_side,phase)]
depth <- totals[,.(gsm,autosomes,mouse_only,fly_only,unique_endpoints,n_A,n_B,
       rx=(mouse_only/fly_only)/(input_mouse_only/input_fly_only),
       control_ratio=input_mouse_only/input_fly_only,spike_support)]
meta <- merge(sample,depth,by="gsm",sort=FALSE)
stopifnot(identical(meta$gsm,roster$gsm),!anyDuplicated(meta,by=c("cell","mark","rep")),
     all(meta$n_A+meta$n_B==meta$autosomes))
stopifnot(nrow(meta) == if (coverage == 13L) 12L else 14L)
saveRDS(meta,metadata)
panel <- esc_panel(50L, metadata=metadata)
print(panel$meta[mark=="ub",.(cell,rep,autosomes,mouse_only,fly_only,control_ratio,cpm_factor,rx_factor)])
write_precise(panel$meta,file.path(out,"conway_ev_scales.tsv"))

# 27i.2  Test the complete-width restriction with a direct recount ----
# Count from the fragment endpoints independently of the 5 kb steps.
# For even widths the earlier central base enters the left-closed bin.
grid <- panel$sites[,.(row,chrom,start,end,held,active,quiet,genic,wt_ac,wt_me3,wt_ub)]
validation <- list()
for (j in seq_len(nrow(meta))) {
  r <- meta[j]
  f <- readRDS(file.path("27_esc/tables","species/full",paste0(r$gsm,".rds")))
  center <- (f$left+(f$left+f$span)-1L)%/%2L
  direct <- integer(nrow(grid))
  for (i in 1:19) {
    ix <- which(grid$chrom==paste0("chr",i))
    x <- sort.int(center[f$ch==i],method="radix")
    direct[ix] <- findInterval(grid$end[ix],x,left.open=TRUE)-findInterval(grid$start[ix],x,left.open=TRUE)
  }
  if (any(direct!=panel$counts[,j])) {
    print(grid[which(direct!=panel$counts[,j])[1L]])
    stop("First unverified 50 kb count in ",r$gsm)
  }
  grid[,(r$gsm):=direct]
  validation[[j]] <- data.table(gsm=r$gsm,run=r$run_accession,source_sha=totals[gsm==r$gsm,sha256],
                      intervals=nrow(grid),positive=sum(direct>0),fragments=sum(direct),
                      autosomes=r$autosomes,fraction=sum(direct)/r$autosomes)
}
write_precise(grid,file.path(out,"conway_ev_50kb_counts.tsv.gz"))
write_precise(rbindlist(validation),file.path(out,"conway_ev_50kb_validation.tsv"))

# 27i.3  Separate a ratio of mean signals from a mean of log ratios ----
# The half-fragment pseudocount is used only for window log changes.
# The first comparison follows H2AK119ub in independently active windows.
groups <- with(grid,list(genome=rep(TRUE,nrow(grid)),WT_active=active,nongene_no_WTme3=quiet,
                         WT_me3=wt_me3,WT_ub=wt_ub))
indices <- paired_rows(panel,"EV","ub")[1L]
x <- panel$counts[groups$WT_active,indices$first]
y <- panel$counts[groups$WT_active,indices$second]
w <- panel$meta$rx_factor[indices$first]
z <- panel$meta$rx_factor[indices$second]
cat("WT-active ub pair 1, calibrated ratio of means",log2((mean(y)*z)/(mean(x)*w)),
    "and mean log change",mean(log2(((y+.5)*z)/((x+.5)*w))),"\n")
values <- density <- spike <- list()
for (assay in assays) {
  pairs <- paired_rows(panel,phase,assay)
  if (is.null(pairs)) next
  for (i in seq_len(nrow(pairs))) {
    a <- panel$meta[pairs$first[i]]
    b <- panel$meta[pairs$second[i]]
    label <- data.table(contrast=phase,mark=assay,rep=i,first=a$gsm,second=b$gsm)
    item <- paste(assay,i)
    spike[[item]] <- cbind(label,data.table(first_rx=a$rx,second_rx=b$rx,log2_rx=log2(b$rx/a$rx),
        fly_change=log2((b$mouse_only/b$fly_only)/(a$mouse_only/a$fly_only)),
        input_change=log2(b$control_ratio/a$control_ratio),fly_min=min(a$spike_support,b$spike_support)))
    for (pop in names(groups)) {
      use <- groups[[pop]]
      x <- panel$counts[use,pairs$first[i]]
      y <- panel$counts[use,pairs$second[i]]
      density[[paste(item,pop)]] <- cbind(label,data.table(pop,n=length(x),rho=cor(x,y,method="spearman"),
        zero_first=sum(x==0),zero_second=sum(y==0),mean_first=mean(x),mean_second=mean(y),
        median_first=median(x),median_second=median(y)))
      for (scale in scales) {
        first <- a[[paste0(scale,"_factor")]]
        second <- b[[paste0(scale,"_factor")]]
        d <- ratio_log2((y+.5)*second/((x+.5)*first))
        values[[paste(item,pop,scale)]] <- cbind(label,data.table(pop,scale,n=length(x),
             first_mean=mean(x)*first,second_mean=mean(y)*second,ratio=log2(mean(y)*second/(mean(x)*first)),
             median=median(d),mean_log=mean(d),q10=quantile(d,.1),q90=quantile(d,.9),
             positive=sum(d>0),negative=sum(d<0),above_one=sum(d>1),below_neg_one=sum(d< -1)))
      }
    }
  }
}
totals_rx <- rbindlist(spike)
stopifnot(max(abs(totals_rx$log2_rx-totals_rx$fly_change+totals_rx$input_change))<1e-12)
print(totals_rx)
write_precise(totals_rx,file.path(out,"conway_ev_spike.tsv"))
write_precise(rbindlist(values),file.path(out,"conway_ev_levels.tsv"))
write_precise(rbindlist(density),file.path(out,"conway_ev_density.tsv"))

# 27i.4  Repeatability of coverage and of genotype response ----
# A high rank correlation between two WT profiles does not imply
# repeatable mutant/control differences. Evaluate both in the same bins.
agreement <- list()
for (assay in c("ub","tri","di")) {
  input <- list(vec_wt=panel$counts[,libraries_for(panel,"vec_wt",assay),drop=FALSE],
                vec_ko=panel$counts[,libraries_for(panel,"vec_ko",assay),drop=FALSE],
                EV=esc_change(panel,assay))
  for (subject in names(input)) {
    if (ncol(input[[subject]])!=2L) next
    for (pop in names(groups)) {
      y <- input[[subject]][groups[[pop]],,drop=FALSE]
      agreement[[paste(assay,subject,pop)]] <- data.table(type=if(subject=="EV")"response" else "level",
          subject,mark=assay,pop,n=nrow(y),rho=cor(y[,1L],y[,2L],method="spearman"))
    }
  }
}
ranking <- rbindlist(agreement)
print(ranking[pop=="WT_active"])
write_precise(ranking,file.path(out,"conway_ev_agreement.tsv"))
cat("Saved unscaled and calibrated window comparisons in",out,"\n")
