# 65_histones/02_crossmark/section_65k_library_shares.R
# How large is the rise in the other mark's peaks compared with
# shifts in local flanks, remote sites and the rest of the library?
# Unit    One library share, then one mutant/control contrast per collection date.
# Inputs  65h territory, 65h4 peak sums, quiet counts and midpoint counts.
# Outputs 65_histones/02_crossmark/tables/{audit_library_shares,audit_shares,
#         midpoint_shares,share_by_date,share_summary,excess_by_date,
#         mean_excess,density,control_lines,mutant_residuals}.tsv
# From research/R in mariner_env run
# Rscript 65_histones/02_crossmark/section_65k_library_shares.R

source("shared/precision.R")
out <- "65_histones/02_crossmark/tables"
libraries <- read.delim(file.path(out,"library_sizes.tsv"))
midpoint <- read.delim(file.path(out,"class_counts.tsv"))
territory <- aggregate(bp~cls,read.delim(file.path(out,"territory.tsv.gz")),sum)

# 1. The audit summed Q15 overlaps over all peaks in a set, then
# divided by eligible fragments. A long fragment can touch two peaks.
# Quiet bins receive one vote per fragment midpoint.
audit <- libraries[c("sample","mark","genotype","date","frag_autosomal_q15",
                     "in_inK27ac_q15","in_inK27me3_q15","quiet")]
audit$share_inK27ac <- audit$in_inK27ac_q15/audit$frag_autosomal_q15
audit$share_inK27me3 <- audit$in_inK27me3_q15/audit$frag_autosomal_q15
audit$share_quiet <- audit$quiet/audit$frag_autosomal_q15
write_precise(audit,file.path(out,"audit_library_shares.tsv"))

# Average biological libraries within date and genotype first. Take
# the log2 ratio second. This gives a date with one mutant the same
# weight as a date with two. Keep the unweighted library mean too.
by_date <- function(d,value) {
  group <- split(seq_len(nrow(d)),d$date)
  do.call(rbind,lapply(names(group),function(date) {
    i <- group[[date]]
    ctrl <- value[i[d$genotype[i]=="ctrl"]]
    mut <- value[i[d$genotype[i]=="mut"]]
    stopifnot(length(ctrl)>0L,length(mut)>0L)
    data.frame(date,n_ctrl=length(ctrl),n_mut=length(mut),
      ctrl=mean(ctrl),mut=mean(mut),log2_ratio=log2(mean(mut)/mean(ctrl)))
  }))
}
example <- audit[audit$mark=="H3K27ac",]
print(by_date(example,example$share_inK27me3))
summarize_share <- function(d,value,cls) {
  paired <- by_date(d,value)
  c <- mean(value[d$genotype=="ctrl"])
  m <- mean(value[d$genotype=="mut"])
  data.frame(mark=d$mark[1],cls,n_dates=nrow(paired),ctrl_share=c,mut_share=m,
    mean_of_dates=mean(paired$log2_ratio),pooled_log2=log2(m/c),
    per_date=paste(sprintf("%+.3f",paired$log2_ratio),collapse=";"))
}
audit_summary <- do.call(rbind,lapply(split(audit,audit$mark),function(d) {
  rbind(summarize_share(d,d$share_inK27ac,"inK27ac"),
        summarize_share(d,d$share_inK27me3,"inK27me3"),
        summarize_share(d,d$share_quiet,"quiet"))
}))
print(audit_summary)
write_precise(audit_summary,file.path(out,"audit_shares.tsv"))

# 2. Use cells instead of full spans. Unlike a sum of overlaps, the
# midpoint count cannot double-count a pair within a given category.
# The closure reference is the library fraction outside its own peaks.
x <- subset(midpoint,mark!="ATAC")
x <- x[order(x$mark,x$sample,x$mapq),]
fields <- c("ac_peak","me3_peak","flank_me3","flank_ac","remote")
for (field in fields) {
  share <- x[[field]]/x$total
  bp <- territory$bp[match(field,territory$cls)]
  x[[paste0("sh_",field)]] <- share
  x[[paste0("dens_",field)]] <- share/(bp/1e6)*1e6
}
x$sh_outside_own <- 1-ifelse(x$mark=="H3K27ac",x$sh_ac_peak,x$sh_me3_peak)
write_precise(x,file.path(out,"midpoint_shares.tsv"))
density <- aggregate(x[x$mapq=="q15",paste0("dens_",fields)],
                     x[x$mapq=="q15",c("mark","genotype")],mean)
density$target_to_remote <- with(density,ifelse(mark=="H3K27ac",dens_me3_peak,dens_ac_peak)/dens_remote)
print(density)
write_precise(density,file.path(out,"density.tsv"))

# 3. The target is always the opposite mark's control peaks. Positive
# excess means the target rose more than the reference on that date.
sets <- split(x,x[c("mark","mapq")])
contrast_set <- function(d) {
  labels <- c(fields,"outside_own")
  summaries <- do.call(rbind,lapply(labels,function(k)
      summarize_share(d,d[[paste0("sh_",k)]],k)))
  rates <- lapply(labels,function(k) by_date(d,d[[paste0("sh_",k)]]))
  names(rates) <- labels
  dated <- do.call(rbind,lapply(labels,function(k) data.frame(cls=k,rates[[k]])))
  acetyl <- d$mark[1]=="H3K27ac"
  target <- if (acetyl) rates$me3_peak else rates$ac_peak
  flank <- if (acetyl) rates$flank_me3 else rates$flank_ac
  excess <- data.frame(date=target$date,target=target$log2_ratio,flank=flank$log2_ratio,
      remote=rates$remote$log2_ratio,outside_own=rates$outside_own$log2_ratio)
  excess$excess_vs_flank <- excess$target-excess$flank
  excess$excess_vs_remote <- excess$target-excess$remote
  excess$excess_vs_closure <- excess$target-excess$outside_own
  tags <- list(mark=d$mark[1],mapq=d$mapq[1])
  list(summary=data.frame(summaries,mapq=d$mapq[1]),dated=data.frame(tags,dated),
       excess=data.frame(tags,excess))
}
contrasts <- lapply(sets,contrast_set)
summary_table <- do.call(rbind,lapply(contrasts,"[[","summary"))
days <- do.call(rbind,lapply(contrasts,"[[","dated"))
excess <- do.call(rbind,lapply(contrasts,"[[","excess"))
mean_excess <- aggregate(excess[4:ncol(excess)],excess[c("mark","mapq")],mean)
print(subset(excess,mapq=="q15"))
print(mean_excess)
write_precise(summary_table,file.path(out,"share_summary.tsv"))
write_precise(days,file.path(out,"share_by_date.tsv"))
write_precise(excess,file.path(out,"excess_by_date.tsv"))
write_precise(mean_excess,file.path(out,"mean_excess.tsv"))

# 4. Can variation among controls explain the mutant observations?
# There are only four or five controls. Check the extrapolation range
# before interpreting any residual as evidence for a specific effect.
check_control <- function(d) {
  d$outside <- log2(d$sh_outside_own)
  d$target <- log2(if (d$mark[1]=="H3K27ac") d$sh_me3_peak else d$sh_ac_peak)
  ctrl <- subset(d,genotype=="ctrl")
  mut <- subset(d,genotype=="mut")
  fit <- lm(target~outside,ctrl)
  expected <- predict(fit,mut)
  residuals <- data.frame(mark=d$mark[1],sample=mut$sample,date=mut$date,observed=mut$target,
        expected,residual=mut$target-expected,
        extrapolated=mut$outside<min(ctrl$outside) | mut$outside>max(ctrl$outside))
  summarize <- function(s,key) {
    b <- coef(lm(target~outside,s))
    data.frame(mark=d$mark[1],genotype=key,n=nrow(s),slope=unname(b[2]),intercept=unname(b[1]),
      min_outside=min(s$sh_outside_own),max_outside=max(s$sh_outside_own))
  }
  list(lines=rbind(summarize(ctrl,"ctrl"),summarize(mut,"mut"),summarize(d,"all")),
       residuals=residuals)
}
q15 <- subset(x,mapq=="q15")
lines <- lapply(split(q15,q15$mark),check_control)
fits <- do.call(rbind,lapply(lines,"[[","lines"))
residuals <- do.call(rbind,lapply(lines,"[[","residuals"))
print(fits)
print(aggregate(residual~mark,residuals,mean))
write_precise(fits,file.path(out,"control_lines.tsv"))
write_precise(residuals,file.path(out,"mutant_residuals.tsv"))
cat("Saved library shares and per-date comparisons in",out,"\n")
