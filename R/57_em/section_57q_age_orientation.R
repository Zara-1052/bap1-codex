# 57_em/section_57q_age_orientation.R
# Can other mice predict which strand will lose less modification in a mutant?
# Unit: one CpG oriented by one young and one old cerebellum, then tested in other mice.
# Inputs: 57a paired EM counts, 57c preferences and the 57f P39 registry.
# Outputs: 57_em/tables/empirical{,_screens}.tsv.gz, empirical_missing.tsv,
# empirical_members.rds and empirical_omissions.rds.
# Working directory: research/R
# Rscript 57_em/section_57q_age_orientation.R

suppressPackageStartupMessages(library(dplyr))
source("57_em/age_direction.R")
data <- em_panel()
registry <- readRDS(file.path(em_tables,"reference_P39.rds"))
external <- external_levels(registry)
w <- external$level$He
h <- external$level$He_H
li <- external$level$Li
nano <- external$level$nano
x <- readRDS(file.path(em_tables,"design.rds"))
chrom <- registry$chrom
groups <- moment_groups[1:7]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
base <- data$min_depth>=3 & registry$same_mm9
d <- external$minimum
support <- list(standard=base & d$He>=3,any_He=base & d$He>=1,deep=base & d$He>=5,
      other=base & d$He>=3 & d$He_H>=3 & d$Li>=3 & d$nano>=5)

# 1. The first selector uses He mouse 1 of each age. The other two
# mice determine whether that direction persists. The original adult
# and P12 control pools only determine the regional gain label.
selector <- age_selector(w,"00")
gain <- screen_sites(data$panel,"11")$gain
i <- which(gain & support$standard & selector$rules$age20)
test <- w[i,selector$test_old,]-w[i,selector$test_young,]
print(head(data.frame(data$panel[i,1:3],selection=selector$change[i,],test,
                     larger_is_minus=selector$second[i])))
cat(length(i),"sites,",sum(selector$second[i]),"with larger change on the reverse strand\n")

# 2. Keep genotype pairs separate before averaging sexes. The two
# technical libraries in each nanopore mouse were pooled in external_levels.
measure_age <- function(screen,pair) {
  batch <- test_batch(screen)
  s <- age_selector(w,pair)
  male <- batch
  female <- batch+2L
  v <- data$percent
  outcomes <- list(discover_young=w[,s$young,],discover_old=w[,s$old,],
     test_young=w[,s$test_young,],test_old=w[,s$test_old,],
     E_control=(v[,male,]+v[,female,])/2,E_mutant=(v[,male+4,]+v[,female+4,])/2,
     E_control_M=v[,male,],E_mutant_M=v[,male+4,],E_control_F=v[,female,],E_mutant_F=v[,female+4,],
     test_young_H=h[,s$test_young,],test_old_H=h[,s$test_old,],
     nanopore=(nano[,1,]+nano[,2,])/2,Li_control=(li[,1,]+li[,2,])/2,Li_mutant=(li[,3,]+li[,4,])/2)
  masks <- screen_sites(data$panel,screen)
  details <- skipped <- members <- estimates <- list()
  for (scope in names(support)) for (group in groups) {
    main <- group %in% c("gain","stable","loss")
    if (!main && scope %in% c("deep","any_He")) next
    eligible <- masks[[group]] & support[[scope]]
    for (rule in names(s$rules)) {
      if (!main && !rule %in% c("age20","one_side")) next
      if (rule %in% c("age20_both","age20_neither") && scope!="standard") next
      rows <- which(eligible & s$rules[[rule]])
      info <- data.frame(screen,batch,age_pair=pair,support=scope,group,rule,
                         n=length(rows),base_n=sum(eligible))
      key <- paste(scope,group,rule)
      members[[key]] <- list(id=info,rows=rows,reverse=s$second[rows])
      if (length(rows)-max(tabulate(chrom[rows],19))<100) {
        skipped[[key]] <- info
        next
      }
      y <- oriented_age(outcomes,s,rows,x,scope=="other")
      sums <- em_sums(cbind(n=1,y),chrom[rows])
      average <- sums[,-1]/sums[,1]
      estimates[[key]] <- average
      details[[key]] <- data.frame(info,t(average[1,]),row.names=NULL)
    }
  }
  cat(screen,pair,length(estimates),"measured groups,",length(skipped),"unavailable\n")
  list(observed=bind_rows(details),skipped=bind_rows(skipped),members=members,fits=estimates)
}
design <- expand.grid(screen=age_screens,pair=age_choices,stringsAsFactors=FALSE)
fits <- parallel::mclapply(seq_len(nrow(design)),function(k)
   measure_age(design$screen[k],design$pair[k]),mc.cores=workers)
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) {print(design[bad[1],]);stop(fits[[bad[1]]])}

# 3. Each choice reuses mice from other choices. Average all 16
# combinations within an omission before calculating a genomic interval.
estimates <- lapply(fits,"[[","fits")
keys <- Reduce(intersect,lapply(estimates,names))
summary <- bind_rows(lapply(keys,function(key) {
  id <- strsplit(key," ",fixed=TRUE)[[1]]
  z <- lapply(estimates,"[[",key)
  pooled <- genomic_interval(Reduce("+",z)/16)
  current <- do.call(rbind,lapply(z,function(d) d[1,]))
  discovery <- rowsum(current,design$pair,reorder=FALSE)/4
  rownames(discovery) <- c("discovery_11","discovery_12","discovery_21","discovery_22")
  data.frame(support=id[1],group=id[2],rule=id[3],pooled,smallest=apply(current,2,min),
             largest=apply(current,2,max),t(discovery),row.names=NULL)
}))
excluded <- bind_rows(lapply(fits,"[[","skipped"))
if (!nrow(excluded)) excluded <- fits[[1]]$observed[0,1:8]
print(summary %>% filter(group=="gain",support=="standard",rule=="age20",
    measure %in% c("discovery_gap","age_gap","age_mean","Bap1_gap","Bap1_mean","Bap1_larger","Bap1_other")) %>%
    select(measure,value,lo,hi,smallest,largest))
write_precise(summary,file.path(em_tables,"empirical.tsv.gz"))
write_precise(bind_rows(lapply(fits,"[[","observed")),file.path(em_tables,"empirical_screens.tsv.gz"))
write_precise(excluded,file.path(em_tables,"empirical_missing.tsv"))
saveRDS(lapply(fits,"[[","members"),file.path(em_tables,"empirical_members.rds"))
saveRDS(estimates,file.path(em_tables,"empirical_omissions.rds"))
cat(nrow(summary),"estimates saved in",em_tables,"\n")
