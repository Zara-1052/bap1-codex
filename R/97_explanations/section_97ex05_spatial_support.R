# 97_explanations/section_97ex05_spatial_support.R
# What changes when the same match must also have external DNA measurements?
# Unit    A matched 500 bp window in one assignment and spatial band.
# Inputs  97ex04 H2AK119ub match, 81d band measurements and spatial masks,
#         85b H2AK119ub signal, 88m01 pool key and 88m14–15 shared positions.
# Outputs 97_explanations/tables/spatial_{support.tsv.gz,positions.tsv.gz,
#         assignments.tsv,means.tsv,ub.tsv}.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex05_spatial_support.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_explanations/tables"
bands <- c("core","mid","outer","full","region")
shared <- c("core","mid","outer")
selected <- "81_joint_sites/selected"
weights <- read.delim(file.path(out,"window_weights.tsv.gz"))
panel <- readRDS(file.path(selected,"panel.rds"))
masks <- readRDS(file.path(selected,"support.rds"))
context <- readRDS("85_window_prediction/tables/context_input.rds")
profiles <- readRDS("88_maturation/tables/figure_windows.rds")
ids <- read.delim("88_maturation/tables/figure_ids.tsv")
stages <- c("P12_C","P12_M","adult_C","adult_M")
external <- c("P7","P21","Granule","weeks7a","weeks7b","weeks79a","weeks79b")
example <- "w11F"

# 1. Keep both row IDs in the link. 'site' counts from zero in the
# earlier 500 bp window panel. 'row' counts from zero in a larger
# collection of windows, peaks and summits. Check the DNA coordinates.
lookup <- panel %>% filter(panel=="window") %>%
     dplyr::select(row,site=ref,chrom,start,end,clean)
raw <- weights %>% filter(population=="read_only") %>%
   dplyr::select(assignment,arm,site,chrom,start,end,weight,ub_log2) %>%
   left_join(lookup,by=c("site","chrom","start","end"),relationship="many-to-one")
stopifnot(!anyNA(raw$row),!anyDuplicated(raw[c("assignment","row")]),
          !anyDuplicated(profiles[c("row","band")]),all(table(profiles$row)==length(shared)))

# 2. At all five spatial measurements, including the center and whole
# 25 kb neighborhood, require every sequence context. A clean region
# excludes the expanded chr8 and chr6 intervals. Follow the discarded
# weights before re-normalizing separately in each group and assignment.
dna <- setNames(lapply(bands,function(band)
  readRDS(file.path(selected,paste0("dna_",band,".rds")))),bands)
fields <- c("nCG","nCAC","nCC","nCTC","nother_CA")
for (band in bands) {
  result <- dna[[band]]
  i <- match(raw$row,result$row)
  stopifnot(!anyNA(i),!anyDuplicated(result$row))
  raw[[band]] <- rowSums(result[i,fields]>0)==length(fields)
}
raw$spatial <- raw$clean & rowSums(raw[bands])==length(bands)
raw$external <- raw$row %in% profiles$row
stopifnot(all(raw$spatial==masks$windows[match(raw$row,masks$row)]),all(!raw$external | raw$spatial))
print(count(raw,arm,spatial,external))
print(head(filter(raw,spatial & !external)))
write_precise(raw,file.path(out,"spatial_support.tsv.gz"))

# 3. Lab profiles can use many more dyads per band. With the external
# references keep only common sites in each band. Thus there are two
# changes to inspect, the window set and the CpGs within it.
locations <- bind_rows(lapply(bands,function(band) {
   data <- dna[[band]]
   data$band <- band
   data %>% filter(row %in% raw$row[raw$spatial]) %>%
     dplyr::select(row,band,width,n=nCG,all_of(paste0("T",0:15)))
}))
supported <- profiles %>% dplyr::select(row,band,common=n,chrom,start,end)
counts <- locations %>% dplyr::select(row,band,width,n) %>%
   left_join(lookup[c("row","chrom","start","end")],by="row",relationship="many-to-one") %>%
   left_join(supported,by=c("row","band","chrom","start","end"),relationship="one-to-one")
stopifnot(sum(!is.na(counts$common))==nrow(profiles),all(counts$n>0))
print(counts %>% filter(band %in% shared) %>% group_by(band) %>%
  summarise(windows=n(),common_windows=sum(!is.na(common)),within_original=sum(n[!is.na(common)]),
            within_common=sum(common,na.rm=TRUE)))
write_precise(counts,file.path(out,"spatial_positions.tsv.gz"))

# 4. Use the correct held-out sample columns at both ages. In each
# weighted mean, one CpG contributes its share of its own window.
# Repeated 500 bp windows contribute once per positive assignment.
arm_levels <- function(data,w,columns) {
   i <- match(w$row,data$row)
   stopifnot(!anyNA(i),!anyDuplicated(data$row),all(w$weight>0))
   values <- data[i,columns]
   names(values) <- c(stages,intersect(external,columns))
   stopifnot(!anyNA(values))
   data.frame(windows=nrow(w),mass=sum(w$weight),dyads=sum(data$n[i]),
              ub_log2=weighted.mean(w$ub_log2,w$weight),
              as.list(vapply(values,weighted.mean,0.0,w=w$weight)))
}
first <- filter(raw,assignment==example,arm=="KR",spatial)
cols <- as.character(ids[ids$assignment==example,stages])
print(ids[ids$assignment==example,])
print(arm_levels(filter(locations,band=="core"),first,cols))

# 5. First use the 81d positions, then hold those positions fixed
# while dropping unsupported windows. Lastly switch to the 88m15
# measurements on the common CpGs in the surviving windows.
spatial <- filter(raw,spatial)
sources <- list(spatial=locations,surviving=filter(locations,band %in% shared),common=profiles)
estimates <- list()
for (population in names(sources)) {
  x <- sources[[population]]
  for (band in unique(x$band)) for (a in ids$assignment) {
    cols <- as.character(ids[ids$assignment==a,stages])
    if (population=="common") cols <- c(cols,external)
    for (group in c("KR","Ac")) {
      w <- spatial[spatial$arm==group & spatial$assignment==a,]
      if (population!="spatial") w <- filter(w,external)
      estimate <- arm_levels(x[x$band==band,],w,cols)
      estimates[[length(estimates)+1L]] <- data.frame(population,band,assignment=a,arm=group,estimate)
    }
  }
}
assigned <- bind_rows(estimates) %>% mutate(P12=P12_M-P12_C,adult=adult_M-adult_C)
means <- assigned %>% group_by(population,band,arm) %>%
   summarise(minimum=min(windows),maximum=max(windows),
      across(all_of(c("ub_log2",stages,external,"P12","adult")),mean),.groups="drop")
print(as.data.frame(filter(means,band=="core"))[c("population","arm","ub_log2",stages,"adult")])
print(filter(means,population=="spatial") %>% dplyr::select(band,arm,adult))
write_precise(assigned,file.path(out,"spatial_assignments.tsv"))
write_precise(means,file.path(out,"spatial_means.tsv"))

# 6. The exposure chosen from the six pairs is distinct from the
# central kilobase statistic used in the drawings. Compare them in
# the same windows and retain the accompanying ATAC response.
chromatin <- spatial %>% left_join(context %>%
    dplyr::select(row,site,Ub_size,center1k_adult_ub_D,center1k_adult_atac_D),
    by=c("row","site"),relationship="many-to-one")
stopifnot(!anyNA(chromatin),max(abs(chromatin$ub_log2-chromatin$Ub_size))<1e-12)
signals <- chromatin %>% group_by(assignment,arm) %>%
  summarise(across(c(ub_log2,center1k_adult_ub_D,center1k_adult_atac_D),
                   ~ weighted.mean(.x,weight)),.groups="drop")
print(signals %>% group_by(arm) %>% summarise(across(where(is.numeric),mean)))
write_precise(signals,file.path(out,"spatial_ub.tsv"))
cat("Saved spatial and common-reference measurements in",out,"\n")
