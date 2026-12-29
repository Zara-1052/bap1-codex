# 57_alternatives/section_57x11_reversal_tests.R
# Do opposite signs in the other mice predict a reversal in an independent pair?
# Unit: a sampled CpG or consecutive pair of CpGs in the same normal age group.
# Inputs: 57a counts, 57x01 assignments, 57x02 definition of adjacent sampled sites.
# Outputs: 57_alternatives/tables/ordering{,_support}.tsv, ordering_screens.tsv.gz,
# reversal_sites.rds and ordering_omissions.rds.
# Working directory: research/R
# Rscript 57_alternatives/section_57x11_reversal_tests.R

suppressPackageStartupMessages(library(dplyr))
source("57_alternatives/opposite_signs.R")
em <- em_panel()
panel <- em$panel
chrom <- match(panel$chrom,autosomes)
window <- count_windows(panel)
cutoffs <- c(0L,5L,10L,15L,20L)
discovery_modes <- c("other_three","opposite_batch")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. Pool read counts in the other three adult pairs. In normal gains
# seek opposite changes of at least ten points on the two strands.
# Inspect the measurement in M1 only after choosing the sites.
a <- assignments[1,]
discover <- discovery_rates(em,a$j,"other_three")
gain <- screen_sites(panel,a$screen)$gain
i <- which(gain & em$min_depth>=3)
delta <- contrasts_at(discover,i,i,"changes")
selected <- opposite(delta,10L)
measured <- contrasts_at(em$percent[,c(a$j,a$j+4),],i,i,"changes")
print(head(data.frame(panel[i[selected],1:3],discovery=delta[selected,],test=measured[selected,])))
cat(length(selected),"selected sites, mean held-out product",
    mean(measured[selected,1]*measured[selected,2]),"squared points\n")

# 2. Both quantities receive the same sign multiplier to keep the
# first discovery measure positive. This leaves the product unchanged.
# Section 57x12 physically reorders the two changes instead.
measure_pair <- function(id) {
  a <- assignments[id,]
  test_data <- em$percent[,c(a$j,a$j+4),]
  masks <- screen_sites(panel,a$screen)
  counts <- members <- results <- list()
  for (discovery in discovery_modes) {
    training <- discovery_rates(em,a$j,discovery)
    for (group in c("gain","loss")) for (test in c("strand","changes","neighbor")) {
      if (test=="neighbor") {
        pairs <- window_neighbors(panel,masks[[group]])
        keep <- em$min_depth[pairs$left]>=3 & em$min_depth[pairs$right]>=3
        i <- pairs$left[keep]
        k <- pairs$right[keep]
      } else i <- k <- which(masks[[group]] & em$min_depth>=3L)
      d <- contrasts_at(training,i,k,test)
      y <- contrasts_at(test_data,i,k,test)
      stopifnot(all(is.finite(d)),all(is.finite(y)))
      for (minimum_pp in cutoffs) {
        j <- opposite(d,minimum_pp)
        chromosomes <- chrom[i[j]]
        after_omission <- length(j)-max(tabulate(chromosomes,19))
        key <- paste(group,test,discovery,minimum_pp)
        counts[[key]] <- data.frame(group,test,discovery,minimum_pp,pair=a$pair,screen=a$screen,
          eligible=length(i),selected=length(j),after_omission,windows=length(unique(window[i[j]])))
        direction <- sign(d[j,1])
        members[[key]] <- cbind(i=i[j],k=k[j],direction)
        if (after_omission<50) next
        first <- y[j,1]*direction
        second <- y[j,2]*direction
        observations <- cbind(first,second,product=first*second,
                 first_discovery=d[j,1]*direction,second_discovery=d[j,2]*direction)
        results[[key]] <- site_means(chromosomes,observations)
      }
    }
  }
  cat(id,length(results),"passes among",length(counts),"selections\n")
  list(counts=counts,members=members,results=results)
}
fits <- parallel::mclapply(rownames(assignments),measure_pair,mc.cores=workers)
names(fits) <- rownames(assignments)
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) stop(fits[[bad[1]]])

# 3. A cutoff is evaluable only if the same comparison has at least
# 50 observations after every deletion in all eight assignments.
supported <- Reduce(intersect,lapply(fits,function(z) names(z$results)))
support <- bind_rows(lapply(fits,function(z) bind_rows(z$counts)))
members <- do.call(c,unname(lapply(fits,"[[","members")))
values <- do.call(c,unname(lapply(fits,function(z) z$results[supported])))
eligible <- bind_rows(lapply(fits,function(z) bind_rows(z$counts[supported])))
print(subset(support,test=="neighbor" & discovery=="other_three" & group=="gain" & minimum_pp==10))
screens <- cbind(eligible,do.call(rbind,lapply(values,function(z) z[1,])))
summary <- combine_assignments(screens[1:6],values)
print(subset(summary,metric=="product" & minimum_pp==10))
write_precise(support,file.path(review_folder,"ordering_support.tsv"))
write_precise(summary,file.path(review_folder,"ordering.tsv"))
write_precise(screens,file.path(review_folder,"ordering_screens.tsv.gz"))
saveRDS(members,file.path(review_folder,"reversal_sites.rds"))
saveRDS(values,file.path(review_folder,"ordering_omissions.rds"))
cat(length(supported),"complete tests and",nrow(summary),"estimates in",review_folder,"\n")
