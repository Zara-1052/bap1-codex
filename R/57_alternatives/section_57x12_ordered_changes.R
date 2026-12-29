# 57_alternatives/section_57x12_ordered_changes.R
# Which side changes in the held-out pair if the two discovery changes have opposite signs?
# Unit: two physical strands of one normal-gain CpG.
# Inputs: 57a counts, 57x11 pooled discovery selections and products.
# Outputs: 57_alternatives/tables/ordered_changes.tsv, ordered_changes_screens.tsv.gz,
# ordered_members.rds and ordered_omissions.rds.
# Working directory: research/R
# Rscript 57_alternatives/section_57x12_ordered_changes.R

suppressPackageStartupMessages(library(dplyr))
source("57_alternatives/opposite_signs.R")
em <- em_panel()
chrom <- match(em$panel$chrom,autosomes)
prior <- read.delim(file.path(review_folder,"ordering_screens.tsv.gz"))
previous <- filter(prior,group=="gain",test=="changes")
discovery_modes <- c("other_three","opposite_batch")
cutoffs <- c(0L,5L,10L,15L)
records <- estimates <- members <- list()

# 1. Select using the same magnitude rule. Move the strand that gained
# in the discovery pools to the first column WITHOUT changing signs in
# the test pool. This preserves the paired product.
for (id in rownames(assignments)) {
  a <- assignments[id,]
  i <- which(screen_sites(em$panel,a$screen)$gain & em$min_depth>=3L)
  y <- contrasts_at(em$percent[,c(a$j,a$j+4L),],i,i,"changes")
  for (discovery in discovery_modes) {
    d <- contrasts_at(discovery_rates(em,a$j,discovery),i,i,"changes")
    for (minimum_pp in cutoffs) {
      take <- opposite(d,minimum_pp)
      first <- 1L+(d[take,1]<0)
      other <- 3L-first
      higher <- y[cbind(take,first)]
      lower <- y[cbind(take,other)]
      selected <- i[take]
      measurements <- cbind(higher,lower,product=higher*lower,mean=(higher+lower)/2,gap=higher-lower,
              disc_higher=d[cbind(take,first)],disc_lower=d[cbind(take,other)])
      stopifnot(min(measurements[,"disc_higher"])>0,max(measurements[,"disc_lower"])<0)
      values <- site_means(chrom[selected],measurements)
      old <- previous[previous$pair==a$pair & previous$screen==a$screen &
            previous$discovery==discovery & previous$minimum_pp==minimum_pp,]
      stopifnot(nrow(old)==1,nrow(measurements)==old$selected,abs(values[1,"product"]-old$product)<1e-8)
      records[[length(records)+1L]] <- data.frame(discovery,minimum_pp,pair=a$pair,screen=a$screen,
              eligible=length(i),selected=length(take),discovery_higher_is_forward=sum(first==1L),
              t(values[1,]),row.names=NULL)
      estimates[[length(estimates)+1L]] <- values
      members[[length(members)+1L]] <- cbind(selected,first)
    }
  }
}
# 2. A positive average product in the test pools cannot establish
# that every individual site changed concordantly. Keep all cutoffs.
screens <- bind_rows(records)
summary <- combine_assignments(screens[1:4],estimates)
print(subset(summary,minimum_pp==10))
write_precise(summary,file.path(review_folder,"ordered_changes.tsv"))
write_precise(screens,file.path(review_folder,"ordered_changes_screens.tsv.gz"))
saveRDS(members,file.path(review_folder,"ordered_members.rds"))
saveRDS(estimates,file.path(review_folder,"ordered_omissions.rds"))
cat(nrow(summary),"ordered changes saved in",review_folder,"\n")
