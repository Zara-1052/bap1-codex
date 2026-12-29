# 29_contacts/section_29p07_partner_signals.R
# Which chromatin and DNA shifts distinguish the same promoter's candidate partners?
# Unit    a retained physical promoter–partner pair with a 4,001 bp partner window
# Inputs  29p06 pairs, 42d atlas and 03b summit windows, 03a PC1 and 29j01 site labels
# Outputs 29_contacts/tables/ pif_sites.rds, pif_split_ac.tsv.gz and separate scope exports
# Working directory research/R
# Rscript 29_contacts/section_29p07_partner_signals.R

library(data.table)
setDTthreads(1L)
source("29_contacts/contact_grid.R")
source("29_polycomb/landmark_signals.R")
source("29_joint/relative_acquisition.R")
links <- readRDS(file.path(p7_tables,"pif_geometry.rds"))
regions <- "03_regions/tables"
location <- c("cluster","chrom","bait_start","bait_end","pif_start","pif_end","active","interaction_ID",
              "tss","multiple_tss","gene","bait","partner","distance","right","center","id","priority")
variables <- c("nref","ncg","ncg_frac","distance_tss","cgi","accessibility","distal","pc_c","pc_d","e_pc_c","e_pc_d",
       "sum_c","sum_d","e_sum_c","e_sum_d","hmc_d","e_hmc_d","atac_c","atac_d","ac_c","ac_d","ub_c","ub_d",
       "me3_c","me3_d","me3_a_d","me3_b_d","k36me2_c","k36me2_d","k36me3_d","ring_c","ring_d","k27me1_c",
       "e_me3_c","e_me3_d","e_ub_c","e_ub_d","e_ac_c","e_ac_d")
act <- c(track_key("adult","ac","ctrl"),track_key("adult","ac","mut"))
stopifnot(length(act)==10L)

# 29p07.1  Match a promoter-linked site to each panel's independent measurements ----
# IDs are zero-based within the original source panel. An identical
# integer in the two panels may denote a different genomic location.
window_values <- function(source,id_field,ids,kind) {
  stopifnot(!anyDuplicated(source[[id_field]]))
  selected <- match(unique(ids),source[[id_field]])
  if (anyNA(selected)) stop("Missing ",kind," partner ",unique(ids)[which(is.na(selected))[1]])
  columns <- c("chrom","start","end","nref","ncg",histone_fields,dna_fields)
  measured <- as.data.table(source[selected,columns,drop=FALSE])
  measured[,c("id","panel","center"):=list(unique(ids),kind,start+2000L)]
  stopifnot(all(measured$end-measured$start==4001L))
  measured
}
normal <- window_values(readRDS("42_lineage/tables/local.rds"),"index_anchor",links[panel=="P7",id],"P7")
gains <- window_values(read_panel("ub","local"),"row",links[panel=="ub",id],"ub")
windows <- rbind(normal,gains)
print(windows[,.(sites=.N,no_shared_cpg=sum(ncg==0)),by=panel])
summary <- cbind(windows[,.(id,panel,chrom,center,ncg,nref)],mark_means(windows),dna_means(windows))
summary[,ncg_frac:=ifelse(nref>0,ncg/nref,NA_real_)]
print(summary[,.(n=.N,median_me3=median(me3_d),median_ac=median(ac_d)),by=panel])

# 29p07.2  Read the 25 kb compartment at the central base ----
# Masked or absent bins retain missing values. Keep these locations
# for paired contrasts, then check membership again for each model.
for (age_name in c("adult","P13")) {
  source <- fread(file.path(regions,paste0(age_name,"_pc1.tsv.gz")),na.strings="NA")
  stopifnot(!anyDuplicated(source,by=c("chrom","start")))
  where <- summary[,.(chrom,start=center%/%25000L*25000L)]
  values <- source[where,on=.(chrom,start)]
  usable <- !is.na(values$clean) & values$clean
  prefix <- if (age_name=="adult") "pc_" else "e_pc_"
  summary[,(paste0(prefix,c("c","d"))):=list(ifelse(usable,values$wt,NA_real_),
                                             ifelse(usable,values$delta,NA_real_))]
}
keys <- c("panel","id","chrom","center")
stopifnot(!anyDuplicated(summary,by=keys))
match_window <- summary[links,on=keys,which=TRUE]
stopifnot(!anyNA(match_window),length(match_window)==nrow(links))
fields <- setdiff(variables,names(links))
annotated <- cbind(links,summary[match_window,..fields])
keep <- c(location,variables,"panel","scope","key")
sites <- annotated[,..keep]
# The ubiquitin-centered panel uses H3K27ac to break ties. It has
# no atlas CPM. The first attempt demanded a nonmissing CPM there.
print(sites[,.(pairs=.N,missing_accessibility=sum(is.na(accessibility)),
               missing_pc1=sum(is.na(pc_d)),missing_CG=sum(is.na(sum_d))),by=.(panel,scope)])
stopifnot(!anyNA(sites$distal),all(is.na(sites$accessibility)==(sites$panel=="ub")))
origin <- joint_sites()
ub <- sites[panel=="ub"]
stopifnot(all(ub$me3_d==origin$me3_d[match(ub$id,origin$row)]))
saveRDS(sites,file.path(p7_tables,"pif_sites.rds"))
for (label in c("training","holdout","all")) {
  selected <- if (label=="all") sites else sites[scope==label]
  write_precise(selected,file.path(p7_tables,paste0("pif_sites_",label,".tsv.gz")))
}

# 29p07.3  Split the acetylation libraries before ranking partners ----
# Keep the first three and last two nominal libraries in each genotype
# separate. 29p14 tests their sensitivity. The animals were not matched by number.
logged <- signal_log(as.matrix(windows[,..act]))
response <- logged[,6:10]-logged[,1:5]
stopifnot(max(abs(rowMeans(response)-summary$ac_d))<1e-6)
splits <- data.table(ac_before=rowMeans(response[,1:3]),ac_after=rowMeans(response[,4:5]),
                    baseline_before=rowMeans(logged[,1:3]),baseline_after=rowMeans(logged[,4:5]))
ac_splits <- cbind(sites[,.(panel,key,id,cluster)],splits[match_window])
write_precise(ac_splits,file.path(p7_tables,"pif_split_ac.tsv.gz"))
saveRDS(windows[,c("panel","id",act),with=FALSE],file.path(p7_tables,"pif_ac_libraries.rds"))
cat("Saved partner signals and split summaries in",p7_tables,"\n")
