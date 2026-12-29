# 57_em/section_57o_same_sites.R
# Do strand differences and average modification resemble two other studies at the same sites?
# Unit: one common CpG with EM and external measurements, within an assignment.
# Inputs: 57a, 57c, 57f counts in common order, sample metadata from 45, 56 and 68.
# Outputs: 57_em/tables/partners_{index,means}.tsv.gz, partners.rds and partner_sites.rds.
# Working directory: research/R
# Rscript 57_em/section_57o_same_sites.R

suppressPackageStartupMessages(library(dplyr))
source("57_em/linked_profiles.R")
data <- em_panel()
panel <- data$panel
x <- readRDS(file.path(em_tables,"design.rds"))
registry <- readRDS(file.path(em_tables,"reference_P39.rds"))
he <- read.delim("45_acquisition/tables/TAB_sources.tsv")
li <- read.delim("56_direction/tables/li_sources.tsv")
cb <- read.delim("68_nanopore/tables/samples.tsv")
groups <- setdiff(moment_groups,"gain_remainder")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
stopifnot(all(panel$pos0==registry$pos),all(match(panel$chrom,autosomes)==registry$chrom),
          all(he$week[he$assay=="WGBS"]==c(7,7,79,79)),
          all(li$sample[li$age=="P39"]==paste0("GSM",6346236:6346239)),
          all(cb$mouse==c(2,2,3,3)),all(cb$tech==rep(1:2,2)))

# 1. Restrict the EM comparison to sites with the same mapped sequence
# in mm9. The main analysis needs both WGBS studies. The chemistry subset
# also needs TAB and all four nanopore libraries.
external <- external_levels(registry)
depth <- external$minimum
base <- data$min_depth>=3 & registry$same_mm9
shared <- pmin(depth$He,depth$Li)
coverage <- list(standard=base & shared>0,deep=base & shared>=3,
                 chemistry=base & shared>0 & depth$He_H>0 & depth$nano>=5)
print(vapply(coverage,sum,0))

# 2. The first comparison uses a male and a female control and mutant
# from batch 2, then two younger and two older external cerebella.
# Subtract the reverse percentage from the forward at every site.
i <- which(coverage$standard & screen_sites(panel,"11")$gain)
y <- em_outcomes(data,i,2)$T_minus
age <- external$level$He[i,,1]-external$level$He[i,,2]
print(head(data.frame(panel[i,1:3],y,age)))
one <- study_products(x[i,],cbind(y,age),registry$chrom[i],panel$code[i],TRUE)
crossed <- project_studies(one$moments$uncentered,TRUE)
lab_change <- ((y[,2]-y[,1])+(y[,4]-y[,3]))/2
age_change <- rowMeans(age[,3:4])-rowMeans(age[,1:2])
print(crossed[,,1])
stopifnot(abs(mean(lab_change*age_change)-crossed["B_delta","other_delta",1])<1e-8)

# 3. On each common subset compare strand orientation and the mean
# separately. The stricter subsets use the model after score adjustment,
# along with uncentered and centered products. Save the means too.
compare_sites <- function(scope,screen) {
  batch <- test_batch(screen)
  masks <- screen_sites(panel,screen)
  arms <- if (scope=="standard") groups else c("gain","stable","loss","gain_KR","gain_Aclow")
  sources <- if (scope=="chemistry") names(external$level) else c("He","Li")
  entries <- means <- moments <- sites <- list()
  for (group in arms) {
    rows <- which(coverage[[scope]] & masks[[group]])
    stopifnot(length(rows)>=200L)
    sites[[paste(scope,screen,group)]] <- rows
    lab <- em_outcomes(data,rows,batch)
    detail <- scope=="standard" && group %in% c("gain","loss","stable")
    for (study in sources) {
      z <- external$level[[study]][rows,,]
      responses <- list(orientation=cbind(lab$T_minus,z[,,1]-z[,,2]),
                        level=cbind(lab$T_mean,(z[,,1]+z[,,2])/2))
      for (signal in names(responses)) {
        info <- data.frame(source=study,coverage=scope,signal,group,screen)
        value <- responses[[signal]]
        result <- study_products(x[rows,],value,registry$chrom[rows],panel$code[rows],detail)
        combine <- study_contrasts(ncol(value))
        rates <- combine$contrast%*%combine$pool%*%result$means[,1]
        means[[length(means)+1L]] <- data.frame(info,batch,n=length(rows),t(rates))
        for (model in names(result$moments)) {
          if (scope!="standard" && model=="score") next
          for (form in c("observed","crossed")) {
            entries[[length(entries)+1L]] <- data.frame(info,model,form,n=length(rows))
            moments[[length(moments)+1L]] <- project_studies(result$moments[[model]],form=="crossed")
          }
        }
      }
    }
  }
  cat(scope,screen,length(entries),"matrices\n")
  list(index=bind_rows(entries),means=bind_rows(means),moments=moments,sites=sites)
}
jobs <- expand.grid(screen=age_screens,scope=names(coverage),stringsAsFactors=FALSE)
results <- parallel::mclapply(seq_len(nrow(jobs)),function(j) compare_sites(jobs$scope[j],jobs$screen[j]),
                              mc.cores=workers)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) {print(jobs[bad[1],]);stop(results[[bad[1]]])}
index <- bind_rows(lapply(results,"[[","index")) %>% mutate(row=row_number()-1L)
means <- bind_rows(lapply(results,"[[","means"))
moments <- do.call(c,lapply(results,"[[","moments"))
sites <- do.call(c,lapply(results,"[[","sites"))
stopifnot(length(moments)==nrow(index),!anyDuplicated(names(sites)))
print(head(means))
write_precise(means,file.path(em_tables,"partners_means.tsv.gz"))
write_precise(index,file.path(em_tables,"partners_index.tsv.gz"))
saveRDS(moments,file.path(em_tables,"partners.rds"))
saveRDS(sites,file.path(em_tables,"partner_sites.rds"))
cat(length(moments),"sets of cross-products saved in",em_tables,"\n")
