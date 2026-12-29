# 46_ring_dna/section_46k_site_measurements.R
# When the same mark rises, do individual loci change DNA in the same direction?
# Unit: a 46a summit and one modification, with batch and region retained.
# Inputs: 46h common grids, 46i context, 46j chromatin signals and
# the original DiffBind tables listed by 03a, for decimal decoding.
# Outputs: 46_ring_dna/tables/{peak_estimates.tsv.gz,properties.rds}
# Working directory: research/R
# Rscript 46_ring_dna/section_46k_site_measurements.R

suppressPackageStartupMessages(library(dplyr))
source("46_ring_dna/summit_dna.R")
source("shared/precision.R")
source("shared/decimal_input.R")
source_paths <- read.delim("03_regions/tables/region_sources.tsv")$path
tables <- "46_ring_dna/tables"
sites <- readRDS(file.path(tables,"anchors.rds"))
regions <- readRDS(file.path(tables,"joint.rds"))
context <- readRDS(file.path(tables,"context.rds"))
chromatin <- readRDS(file.path(tables,"chromatin.rds"))
pools <- dna_pools()
marks <- c("mc","hmc","total")
gu_names <- c("WT","a1","a2","dN")
labels <- c("P12_ctrl","P12_mut","adult_ctrl","adult_mut")
halves <- list(all=1:4,B1=c(1L,3L),B2=c(2L,4L))
data.table::setDTthreads(2L)
stopifnot(all(regions$center==sites$center),all(regions$row==sites$row),
          identical(dimnames(regions$joint)[[3]],c(lab_fields(pools),gu_ids)))

# 1. Match corresponding positions in each genotype group. B1 and B2
# refer to the P12 suffix or adult collection batch. The four differences
# describe pool contrasts and do not pair individual mice across ages.
at_core <- select(sites,panel,row,chrom,center,direction,ub_direction,ring_direction,
                 atac_direction,ac_direction,me3_direction,cgi,tss_dist,N_core,gu_N_core)
for (mark in marks) {
  cols <- paste0(pools$sample_id,"_",mark)
  v <- regions$lab[,"core",cols]
  for (i in seq_along(labels)) {
    j <- 4L*(i-1L)+1:4
    at_core[[paste(mark,labels[i],sep="_")]] <- rowMeans(v[,j])
  }
  for (k in 1:2) {
    matched <- halves[[k+1L]]
    at_core[[paste0(mark,"_b",k)]] <- rowMeans(v[,12L+matched]-v[,8L+matched])
  }
  at_core[[paste0(mark,"_adult")]] <- rowMeans(v[,13:16])-rowMeans(v[,9:12])
  at_core[[paste0(mark,"_early")]] <- rowMeans(v[,5:8])-rowMeans(v[,1:4])
  joint <- regions$joint[,"core",cols]
  at_core[[paste0(mark,"_delta_joint")]] <- rowMeans(joint[,13:16])-rowMeans(joint[,9:12])
}
for (k in 1:4)
  at_core[[paste0("Gu_",gu_names[k])]] <- rowMeans(regions$joint[,"core",gu_ids[2L*k-c(1L,0L)]])
print(head(at_core[at_core$panel=="ub" & at_core$direction=="gain",
   c("chrom","center","ring_direction","ac_direction","total_b1","total_b2","total_adult")]))
write_precise(at_core,file.path(tables,"peak_estimates.tsv.gz"))

# 2. Preserve baseline and response for each anatomical cohort. Gu
# comparisons use P21 cortical nuclei with two libraries per perturbation.
dna <- list()
for (zone in c("core","near","flank")) {
  for (age in c("P12","adult")) for (mark in marks) {
    v <- regions$lab[,zone,paste0(pools$sample_id[pools$stage==age],"_",mark)]
    for (name in names(halves)) {
      i <- halves[[name]]
      prefix <- paste(zone,age,mark,name,sep="_")
      dna[[paste0(prefix,"_c")]] <- rowMeans(v[,i])
      dna[[paste0(prefix,"_d")]] <- rowMeans(v[,i+4L]-v[,i])
    }
  }
  for (k in 1:4) {
    v <- regions$joint[,zone,gu_ids[2L*k-c(1L,0L)]]
    prefix <- paste("Gu",zone,gu_names[k],sep="_")
    dna[[prefix]] <- rowMeans(v)
    dna[[paste0(prefix,"_r1")]] <- v[,1]
    dna[[paste0(prefix,"_r2")]] <- v[,2]
  }
  total <- regions$joint[,zone,paste0(pools$sample_id[9:16],"_total")]
  dna[[paste0("Gu_",zone,"_delta_lab")]] <- rowMeans(total[,5:8]-total[,1:4])
}

# 3. Restore the text handoffs for fitted fields. The original parser
# rounds a few values at the last decimal. The direction flags are
# identical, yet these differences can affect the stopping rule in 46q.
# Find the source by label and verify the peak row before assigning it.
files <- grep("diffbind_results",source_paths,value=TRUE)
tokens <- c(ub="K119ub",ring="Ring1B",ac="K27ac",me3="K27me3",atac="ATAC")
columns <- c("Fold","FDR","Conc_ctrl","Conc_mut")
for (name in names(tokens)) {
  path <- grep(tokens[[name]],files,value=TRUE)
  stopifnot(length(path)==1L)
  raw <- tsv_decimal(path,c("Peak_Chr","Summit_Start","Summit_End",columns))
  # DiffBind -> 03a regions -> core panel -> 46h anchors.
  release <- reparse_decimal(raw[columns])
  anchor <- reparse_decimal(release)
  index <- sites[[paste0(name,"_source_row")]]
  observed <- which(!is.na(index))
  own <- which(sites$panel==name)
  stopifnot(all(raw$Peak_Chr[index[observed]]==sites$chrom[observed]),
            all((raw$Summit_Start[index[own]]+raw$Summit_End[index[own]])%/%2-1==sites$center[own]))
  for (field in columns) {
    if (length(own)) sites[[field]][own] <- anchor[[field]][index[own]]
    if (field!="Conc_mut") {
      key <- paste(name,field,sep="_")
      value <- anchor[[field]][index]
      stopifnot(identical(is.na(value),is.na(sites[[key]])),
                max(abs(value-sites[[key]]),na.rm=TRUE)<1e-13)
      sites[[key]] <- value
    }
  }
}

# 4. Before joining check both the peak row and the summit base. A
# numeric row on one panel may be a completely different peak on the other.
keys <- c("panel","row","chrom","center")
for (x in list(chromatin,context)) for (key in keys) stopifnot(all(x[[key]]==sites[[key]]))
properties <- bind_cols(sites,as.data.frame(dna),context[setdiff(names(context),keys)],
                        chromatin[setdiff(names(chromatin),keys)])
stopifnot(all(properties$cpg==properties$near_nref),
  max(abs(at_core$total_adult-properties$core_adult_total_all_d))<1e-6,
  max(abs(at_core$total_early-properties$core_P12_total_all_d))<1e-6)
print(properties %>% filter(ub_direction=="gain",ring_direction=="gain") %>%
       group_by(panel,ac_direction) %>% summarise(n=n(),dna=mean(core_adult_total_all_d),
             ring=mean(near_adult_ring_d),ub=mean(near_adult_ub_d),.groups="drop"))
saveRDS(properties,file.path(tables,"properties.rds"))
cat(nrow(properties),"sites with",ncol(properties),"fields in",tables,"\n")
