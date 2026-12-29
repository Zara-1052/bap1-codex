# 29_normal_reference/section_29no02_twofold.R
# How common is a greater than twofold rise in H3K27me1 with normal age?
# Unit    a submitted early and late pair or one independently counted coding gene
# Inputs  29no01 sheet 9C, 29c12–14 normal counts, models and eligibility
# Outputs 29_normal_reference/tables/ normal_twofold.tsv, worksheet changes, measurement matrix and filters
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no02_twofold.R

library(data.table)
setDTthreads(1L)
source("29_coding/block_measurements.R")
out <- "29_normal_reference/tables"
paper <- as.data.table(tsv_decimal(file.path(out,"parmar_9C.tsv.gz")))
d <- fread(file.path(study_tables,"coding_methyl_forms.tsv.gz"))
samples <- fread(file.path(study_tables,"coding_normal_libraries.tsv"))
counts <- fread(file.path(study_tables,"coding_normal_counts.tsv.gz"))[scope=="coding" & mode=="map30"]
models <- fread(file.path(study_tables,"coding_normal_models.tsv.gz"),dec=".")
summary_row <- function(name,group,x,early=NA_integer_,late=NA_integer_) {
  observed <- x[!is.na(x)]
  bounds <- quantile(observed,c(.1,.9),names=FALSE)
  data.table(scale=name,group=group,n=length(x),measured=length(observed),positive=sum(observed>0),
       negative=sum(observed<0),same=sum(observed==0),greater_twofold=sum(observed>1),
       less_half=sum(observed< -1),median=median(observed),p10=bounds[1L],p90=bounds[2L],
       early_zero=early,late_zero=late)
}

# 29no02.1  A zero late signal is below half the early value ----
# Keep its log ratio at minus infinity. Preserve physical row
# order because the sheet has no gene identifiers.
stopifnot(nrow(paper)==20994L,all(paper$early>0),all(paper$late>=0))
paper[,excel_row:=.I+1L]
paper[,log2_change:=log2(late/early)]
stopifnot(sum(paper$log2_change>1)==526L,sum(paper$late>2*paper$early)==526L)
print(paper[late==0])
rows <- list(summary_row("Fig9C","submitted_rows",paper$log2_change,0L,sum(paper$late==0)))
write_precise(paper,file.path(out,"worksheet_changes.tsv.gz"))

# 29no02.2  Keep the independently measured genes separate ----
# Use fragments per kb per million, P94 divided by P12.
# Compare arithmetic means and all four cross-age pairs.
# A double zero has no ratio and no direction.
matched <- counts[match(d$id,id)]
stopifnot(nrow(d)==17936L,!anyDuplicated(counts$id),identical(matched$id,d$id),
          all(matched$bp==d$retained_bp),identical(samples$condition,c("P12","P12","P94","P94")))
rates <- sweep(as.matrix(matched[,samples$key,with=FALSE])*1e9/d$retained_bp,2L,samples$map30,"/")
groups <- list(all=rep(TRUE,nrow(d)),expressed=d$expressed,long=d$expressed & d$gene_bp>=100000L)
values <- cbind(d[,.(id,expressed,gene_bp,retained_bp)],as.data.table(rates))
pairs <- list(arithmetic_means=list(1:2,3:4))
for (i in 1:2) for (j in 1:2) pairs[[paste0("P12_",i,"_P94_",j)]] <- list(i,2L+j)
for (name in names(pairs)) {
  arms <- pairs[[name]]
  early <- rowMeans(rates[,arms[[1L]],drop=FALSE])
  late <- rowMeans(rates[,arms[[2L]],drop=FALSE])
  x <- log2(late/early)
  values[,(name):=x]
  for (group in names(groups)) {
    use <- groups[[group]]
    rows[[length(rows)+1L]] <- summary_row(name,group,x[use],sum(early[use]==0),sum(late[use]==0))
  }
}

# 29no02.3  Compare the adjusted log scale and available gene models ----
# The density calculation adds 0.025 before the log. Model
# estimates can be absent after their expression filters.
v <- historical_log(rates+.025)
values[,course_density:=rowMeans(v[,3:4])-rowMeans(v[,1:2])]
for (name in c("course_density",unique(models$model))) {
  if (name!="course_density") {
    tab <- models[model==name]
    stopifnot(!anyDuplicated(tab$id))
    values[,(name):=tab$logFC[match(d$id,tab$id)]]
  }
  for (group in names(groups)) rows[[length(rows)+1L]] <- summary_row(name,group,values[[name]][groups[[group]]])
}
summary <- rbindlist(rows)
stopifnot(all(summary$positive+summary$negative+summary$same==summary$measured))
print(summary[group %in% c("all","submitted_rows"),.(scale,n,measured,greater_twofold,less_half,median)])
write_precise(summary,file.path(out,"normal_twofold.tsv"))
write_precise(values,file.path(out,"coding_age_contrasts.tsv.gz"))
cat("Saved age measurements in",out,"\n")
