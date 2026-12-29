# 87_activity_limits/section_87u06_disjoint_ranks.R
# Do the strongest normal sites also show the greatest change?
# Unit: one fixed site ranked outside the test collection, then one library × decile.
# Inputs: 87t02 site counts and unique autosomal library depths.
# Outputs: tables/decile_members.rds, decile_libraries.tsv.gz, decile_inputs.rds and split_samples.tsv.
# Working directory: research/R
# Rscript 87_activity_limits/section_87u06_disjoint_ranks.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_limits/profile_data.R")
source("87_activity_limits/activity_ranks.R")
panel <- read_profiles()
x <- panel$sites
m <- panel$libraries
k <- 10L

# 1. For example, hold out the first adult acetylation date and
# rank every active atlas site with only the other adult controls.
# Exclude those ranking dates from the ubiquitin sample too.
atlas <- filter(x,panel=="lineage")
adult <- filter(m,age=="adult")
first <- min(adult$date[adult$mark=="ac"])
rankers <- filter(adult,mark=="ac",date!=first,genotype=="ctrl")
held <- filter(adult,mark=="ub",!date %in% rankers$date)
rank_cpm <- mean_in_order(profile_cpm(atlas,rankers))
decile <- rank_bins(rank_cpm,k)
print(table(decile))
print(round(bin_means(profile_cpm(atlas,held,TRUE),decile),3))

# 2. Four external panels ask different questions. The 'other'
# subset removes the two strict classes. 'Active' uses sites with
# reproducible acetylation at both endpoints.
frank <- x$panel=="frank"
panels <- list(frank=frank,lineage=x$panel=="lineage",
             frank_other=frank & !x$label %in% c("Early","Late"),
             frank_active=frank & x$label=="Both")
masks <- list(original=rep(TRUE,nrow(x)),extended_mask=outside_extended_cre(x))
splits <- tidyr::expand_grid(panel=names(panels),subset=names(masks),age=ages)
members <- inputs <- measurements <- identities <- list()
for (i in seq_len(nrow(splits))) {
  label <- splits[i,]
  id <- which(panels[[label$panel]] & masks[[label$subset]])
  z <- x[id,]
  libraries <- m[m$age==label$age,]
  ac <- filter(libraries,mark=="ac")
  for (d in sort(unique(ac$date))) {
    ranking <- filter(ac,date!=d,genotype=="ctrl")
    rank_cpm <- mean_in_order(profile_cpm(z,ranking))
    bin <- rank_bins(rank_cpm,k)
    size <- tabulate(bin,k)
    stopifnot(min(size)>=100)
    name <- paste(label$panel,label$subset,label$age,d,sep="_")
    members[[name]] <- data.frame(row=id,source_index=z$source_index,rank_cpm,bin)
    meta <- data.frame(label,ac_hold=d,rank_dates=paste(sort(unique(ranking$date)),collapse="|"),
                         k,n_sites=nrow(z),n_controls=nrow(ranking))
    test <- list(ac=filter(ac,date==d),ub=filter(libraries,mark=="ub",!date %in% ranking$date))
    identities[[name]] <- bind_rows(ranking=ranking,test_ac=test$ac,test_ub=test$ub,.id="role") %>%
        transmute(split=name,role,sample,date,genotype,mark)
    for (mark in names(test)) {
      sample <- test[[mark]]
      stopifnot(!any(sample$date %in% ranking$date),nrow(sample)>=2,
                sum(sample$genotype=="ctrl")*2==nrow(sample))
      center <- bin_means(profile_cpm(z,sample),bin)
      outside <- bin_means(profile_cpm(z,sample,TRUE),bin)
      signals <- if (mark=="ac") list(center=center,flanks=outside,
            minus_flanks=center-1001/16000*outside) else list(center=center,shoulders=outside)
      for (zone in names(signals)) {
        tag <- data.frame(meta,mark,zone)
        y <- signals[[zone]]
        inputs[[length(inputs)+1L]] <- list(key=tag,measurements=y,sample=sample,n=size,
                                       rank_cpm=as.vector(bin_means(matrix(rank_cpm,ncol=1),bin)))
        # One sample per column, ten bins per sample. Vectorize in
        # bin order to make the library denominator easy to audit.
        j <- rep(seq_len(nrow(sample)),times=k)
        b <- rep(seq_len(k),each=nrow(sample))
        measurements[[length(measurements)+1L]] <- data.frame(tag[rep(1,length(j)),],
            sample=sample$sample[j],bin=b,n=size[b],genotype=sample$genotype[j],
            date=sample$date[j],mean_cpm=as.vector(t(y)),row.names=NULL)
      }
    }
  }
}
values <- bind_rows(measurements)
print(count(values,mark,zone))
write_precise(values,file.path(limit_tables,"decile_libraries.tsv.gz"))
write_precise(bind_rows(identities),file.path(limit_tables,"split_samples.tsv"))
saveRDS(members,file.path(limit_tables,"decile_members.rds"))
saveRDS(inputs,file.path(limit_tables,"decile_inputs.rds"))
cat(length(members),"rankings and",nrow(values),"library means in",limit_tables,"\n")
