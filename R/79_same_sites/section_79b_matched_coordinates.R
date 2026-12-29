# 79_same_sites/section_79b_matched_coordinates.R
# Which normally gaining windows have a shared strand observation?
# Unit: a positive-weight window in any assignment and each sampled common CpG.
# Inputs: 55b2 core weights, 45l windows, 79a dyads and assignment columns.
# Outputs: 79_same_sites/regions/{KR.bed,Ac.bed,windows.tsv.gz,CpGs.tsv.gz,SHA256SUMS}
# and full-precision tables in 79_same_sites/tables/matched.rds
# Working directory: research/R
# Rscript 79_same_sites/section_79b_matched_coordinates.R

suppressPackageStartupMessages(library(dplyr))
source("79_same_sites/linked_sites.R")
weights <- control_weights()
grid <- read_grid()
dyads <- same_panel()
jobs <- chemical_assignments()
assignment <- screen_assignments()
ordered <- assignment$column
stopifnot(identical(ordered,paste0("w",names(jobs))))

# 1. Take the union before restricting to complete CpGs. A single site
# can receive positive mass in several screens, always in the same arm.
core <- weights %>% filter(mode=="core",model=="calibrated")
membership <- distinct(core,site,case)
stopifnot(all(core$weight>0),!anyDuplicated(core[c("early","adult","test_sex","site")]),
          !anyDuplicated(membership$site))
q <- grid[membership$site+1L, ]
stopifnot(all(q$flag_both==membership$case),all(q$flag_ac_loss!=membership$case),
          all(q$end==q$start+500L),all(q$start%%500L==0))
windows <- data.frame(q[c("chrom","start","end")],site=membership$site,
       group=ifelse(membership$case,"KR","Ac"),q[c("n","gain_votes","k4_d","ring_d","ac_d")]) %>%
  mutate(window=paste(group,chrom,start,sep="_")) %>% arrange(match(chrom,autosomes),start)
stopifnot(!anyDuplicated(windows$window),!anyDuplicated(windows[c("chrom","start")]))
print(count(windows,group))

# 2. Retain only sampled tail dyads with both strands in all 24
# libraries. The same 24 adult contributors each occur in both assays.
keys <- c("site","chrom","start")
candidate <- filter(dyads,eligible)
unrepresented <- anti_join(candidate,windows,by=keys)
common <- inner_join(candidate,select(windows,all_of(keys),window),by=keys,relationship="many-to-one") %>%
        arrange(match(chrom,autosomes),pos0) %>% mutate(end0=pos0+1L) %>%
        select(chrom,pos0,end0,window,site,panel_index,all_of(same_scores))
stopifnot(!anyDuplicated(common$panel_index),nrow(common)+nrow(unrepresented)==nrow(candidate))
windows$strand_CpGs <- tabulate(match(common$site,windows$site),nbins=nrow(windows))
stopifnot(sum(windows$strand_CpGs)==nrow(common))
cat(nrow(unrepresented),"common tail dyads outside the union\n")
print(head(unrepresented[c("chrom","pos0","site")]))
print(windows %>% group_by(group) %>% summarise(windows=n(),represented=sum(strand_CpGs>0),sites=sum(strand_CpGs)))

# 3. A mean weight is a convenient description of the union. To estimate
# the effect, use the assignment-specific columns with their own pools.
for (key in names(jobs)) {
  job <- jobs[[key]]
  per_arm <- lapply(same_arms,function(arm) arm_weights(grid,core,job,"core",arm))
  mass <- per_arm[[1]]+per_arm[[2]]
  windows[[paste0("w",key)]] <- mass[windows$site+1L]
}
windows$assignments <- rowSums(windows[ordered]>0)
windows$mean_weight <- rowMeans(windows[ordered])
stopifnot(all(windows$assignments %in% 1:8),all(abs(colSums(windows[ordered])-2)<1e-9))
for (arm in same_arms) stopifnot(max(abs(colSums(windows[windows$group==arm,ordered])-1))<1e-9)
bed <- c("chrom","start","end","window")
windows <- windows %>% select(all_of(bed),group,site,n,strand_CpGs,gain_votes,k4_d,ring_d,ac_d,
                           assignments,mean_weight,all_of(ordered))
example <- windows[which(windows$strand_CpGs>=2)[1], ]
print(example)
print(filter(common,site==example$site))

# 4. BED and CpG coordinates are zero-based, half-open. Keep the exact
# weights in RDS and an additional 16-significant-digit transfer table.
saveRDS(list(windows=windows,CpGs=common),file.path(same_tables,"matched.rds"))
for (arm in same_arms) data.table::fwrite(windows[windows$group==arm,bed],
   file.path(same_bed,paste0(arm,".bed")),sep="\t",quote=FALSE,col.names=FALSE)
write_precise(windows,file.path(same_bed,"windows.tsv.gz"),digits=16L)
write_precise(common,file.path(same_bed,"CpGs.tsv.gz"),digits=16L)
files <- c("KR.bed","Ac.bed","assignments.tsv","windows.tsv.gz","CpGs.tsv.gz")
sha <- vapply(file.path(same_bed,files),function(f) digest::digest(file=f,algo="sha256"),"")
writeLines(paste(sha,files,sep="  "),file.path(same_bed,"SHA256SUMS"))
cat("Saved",nrow(windows),"windows and",nrow(common),"CpGs in",same_bed,"\n")
