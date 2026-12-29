# 31_panels/section_31l2_volcanoes.R
# How many significant PC1 changes switch compartment sign, and how were the figure axes set?
# Unit  a displayed bin, domain or adult loop, plus one variance percentage per PCA axis
# Inputs  31b2 support and statistics, 31l sample PCA, 31a3 domains and 31q2 loop selections
# Outputs  tables/homer/{display_bins,display_loops}.tsv.gz, display_domains.tsv,
#          plotted_counts.tsv, display_variance.tsv and earlier_histogram.tsv
# Working directory  research/R. Rscript 31_panels/section_31l2_volcanoes.R

library(data.table)
source("shared/precision.R")
source("shared/decimal_input.R")
setDTthreads(1L)
out <- "31_panels/tables/homer"
staging <- "31_panels/historical/staging"
ages <- c("P13","adult")
limit <- c(-1.5,2.1)
floor_p <- 1e-300
clip <- 3

# 31l2.1  A movement toward A need not move a bin across zero
# S1A/B use the adjusted P value, overwriting the nominal quantity
# in the earlier data loader. Only the superseded plot clips at 3.
# Figure 1B restricts both PC1 axes but computes r before that clipping.
display <- rbindlist(setNames(lapply(ages,function(age) {
    d <- readRDS(file.path(out,paste0(age,"_bin_tests.rds")))
    d[display==TRUE,.(chrom,start,pc1_ctrl,pc1_mut,dPC1,p,padj,call,flip,earlier_call)]
}),ages),idcol="age")
# The lab reloaded the original differential CSV before adding the
# moderated P columns. That decimal transfer matters at histogram edges.
display[,dPC1 := reparse_decimal(data.frame(value=dPC1))$value]
display[,neglog10q := -log10(pmax(padj,floor_p))]
display[,toward := fcase(call & dPC1>0,"A",call & dPC1<0,"B",default="NS")]
display[,prior_height := pmin(neglog10q,clip)]
display[,visible := age=="P13" | (between(pc1_ctrl,limit[1],limit[2]) & between(pc1_mut,limit[1],limit[2]))]
display[,opposite_sign := pc1_ctrl*pc1_mut<0]
counts <- display[,.(n=.N,changed=sum(call),toward_A=sum(toward=="A"),toward_B=sum(toward=="B"),
              flip=sum(flip),opposite_sign=sum(opposite_sign),both=sum(call & flip),outside=sum(!visible),
              capped_earlier=sum(neglog10q>clip),r=cor(pc1_ctrl,pc1_mut)),by=age]
counts[,r_squared := r^2]
counts[,switch_rate := 100*flip/n]
counts[,x_limit := max(abs(display$dPC1))*1.03]
counts[,y_limit := ceiling(max(display$neglog10q)*2)/2+.25]
print(counts)
print(display[call & !flip][1])
write_precise(display,file.path(out,"display_bins.tsv.gz"))
write_precise(counts,file.path(out,"plotted_counts.tsv"))

# The earlier P13 display used an 80-bin histogram, with an inclusive
# final right boundary. Keep the bin limits and heights for that version.
delta <- display[age=="P13",dPC1]
edges <- min(delta)+(0:80)*(diff(range(delta))/80)
edges[81L] <- max(delta)
membership <- findInterval(delta,edges,rightmost.closed=TRUE)
histogram <- data.table(left=head(edges,-1),right=tail(edges,-1),n=tabulate(membership,80))
stopifnot(sum(histogram$n)==length(delta))
write_precise(histogram,file.path(out,"earlier_histogram.tsv"))

# 31l2.2  The paper displayed variance rounded twice
# The original scores and their sample labels remain in 31l. Rounding
# 89.489 first to one place and then to the nearest even integer gives
# a different label from rounding once at full precision.
variance <- fread("31_panels/tables/s1_variance.tsv")
for (axis in c("PC1_var","PC2_var")) {
    variance[,(paste0(axis,"_staged")):=round(get(axis),1)]
    variance[,(paste0(axis,"_printed")):=round(round(get(axis),1))]
    variance[,(paste0(axis,"_direct")):=round(get(axis))]
}
print(variance)
write_precise(variance,file.path(out,"display_variance.tsv"))

# 31l2.3  Figure 1D uses two decision thresholds and Figure 2A uses one
# The domain cutoff includes an absolute inclusion change of at least
# 0.1. The loop plot sets its frame from the significant points only.
domains <- fread(file.path(out,"domain_labels.tsv"))[in_figure==TRUE]
domains[,neglog10q := -log10(pmax(q,floor_p))]
domains[,state := fifelse(category=="invariant","NS",category)]
loops <- rbindlist(setNames(lapply(c("dec19","later_lab"),function(version) {
    d <- fread(file.path(staging,version,"F2A_loop_volcano.tsv.gz"))
    d[,neglog10q := -log10(pmax(FDR,floor_p))]
    d[,state := fcase(direction=="up_in_mutant","up",direction=="down_in_mutant","down",default="NS")]
    d[,x_limit := 1.06*max(abs(logFC[significant]))]
    d[,y_limit := 1.05*max(neglog10q[significant])]
    d[,visible := abs(logFC)<=x_limit & neglog10q<=y_limit]
    d
}),c("dec19","later_lab")),idcol="edition")
print(domains[,.N,by=state])
print(loops[,.(n=.N,visible=sum(visible)),by=.(edition,state)])
write_precise(domains,file.path(out,"display_domains.tsv"))
write_precise(loops,file.path(out,"display_loops.tsv.gz"))
cat("Saved all plotted values and original visibility limits in",out,"\n")
