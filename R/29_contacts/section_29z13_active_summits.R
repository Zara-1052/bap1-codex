# 29_contacts/section_29z13_active_summits.R
# Which of the active ubiquitin gains near Zic acquire a mark or touch a published P7 partner?
# Unit    one qualifying adult H2AK119ub summit and its 4,001 bp measurements
# Inputs  29j02 joint population, 29r04 RING1B, 29p02 P7 pairs and 03b signal panels
# Outputs 29_contacts/tables/ zic_summits.tsv, zic_summit_libraries.rds and contact memberships
# Working directory research/R
# Rscript 29_contacts/section_29z13_active_summits.R

library(data.table)
setDTthreads(1L)
source("29_contacts/zic_regions.R")
source("29_polycomb/landmark_signals.R")
source("shared/decimal_input.R")
all_sites <- fread("29_joint/tables/joint_sites_all.tsv.gz",na.strings="NA")
ring <- fread("29_raw/tables/ring_site_support.tsv.gz",na.strings=c("NA",""))
partners <- fread(file.path(zic_root,"zic_riegman.tsv"))
panel <- as.data.table(read_panel("ub","local"))
examples <- c("ub_295","ub_223","ub_1912","ub_2858")

# 29z13.1  Keep the complete candidate list before selecting examples ----
# This screen used the inclusive coordinate range. Only the exact
# one-base summit determines its assigned P7 fragment.
selected <- all_sites[chrom==zic_chr & between(center,limits[1],limits[2])][order(center)]
ids <- as.integer(sub("^ub_","",selected$landmark))
stopifnot(!anyNA(ids),!anyDuplicated(ids),all(examples %in% selected$landmark))
raw <- panel[match(ids,row)]
raw[,region:=selected$landmark]
stopifnot(all(raw$start==selected$center-2000L),all(raw$end==selected$center+2001L))
other <- ring[match(selected$landmark,landmark)]
stopifnot(all(other$center==selected$center),all(other$chrom==selected$chrom),
          identical(other$relative_new,selected$relative_new))
saveRDS(raw,file.path(zic_root,"zic_summit_libraries.rds"))

# 29z13.2  Match the expression and chromatin annotations by landmark ----
# Retain both the full precision values from 29j02 and the original
# eight-digit text handoff used for the first part of this display.
summaries <- mark_means(raw)
confirmed <- c("ub_d","ac_d","me3_d","k36me2_d","e_me3_d")
for (key in confirmed) stopifnot(all(summaries[[key]]==selected[[key]]))
source_fields <- names(selected)[vapply(selected,is.double,TRUE)]
rounded <- as.data.frame(lapply(selected[,..source_fields],function(v) sprintf("%.8g",v)))
for (key in source_fields) rounded[[key]][is.na(selected[[key]])] <- NA_character_
printed <- copy(selected)
printed[,(source_fields):=reparse_decimal(rounded)]
more <- setdiff(names(summaries),names(selected))
support <- c("all_name","nearest_name","nearest_type","ring_gain","ring_touched",
             "map30_both_strict","unique_both_strict","map30_LFC")
additional <- cbind(summaries[,..more],dna_means(raw),other[,..support])

# 29z13.3  Count interactions and unique restriction fragments separately ----
# A summit can overlap one fragment with two published promoter links.
# The two H3K27me3 acquisitions are in a shared Hi-C bin but appear
# separately in this summit-centered analysis.
site_points <- centered_region(selected,0L)
pif_ranges <- partners[,.(chrom=pif_chrom,start=pif_start,end=pif_end)]
hit <- matches(site_points,pif_ranges)
links <- cbind(selected[hit$i,.(landmark,center)],partners[hit$j,.(interaction_ID,bait_position,PIF_position,active)])
print(links[landmark %in% examples])
per_site <- links[,.(n_contacts=.N,n_marked_contacts=sum(active),
                     PIFs=paste(sort(unique(PIF_position),method="radix"),collapse=",")),by=landmark]
all_links <- per_site[match(selected$landmark,landmark),.(n_contacts,n_marked_contacts,PIFs)]
all_links[is.na(n_contacts),c("n_contacts","n_marked_contacts","PIFs"):=list(0L,0L,NA_character_)]
summits <- cbind(selected,additional,all_links)
print(summits[,.(landmark,center,Fold,early,k36,me3_d,ring_gain,relative_new,n_contacts)])
saveRDS(summits,file.path(zic_root,"zic_summits.rds"))
write_precise(cbind(printed,additional,all_links),file.path(zic_root,"zic_summits.tsv"))
fwrite(links,file.path(zic_root,"zic_summit_links.tsv"),sep="\t")
cat(sprintf("Saved all %d eligible summits and %d P7 interactions in %s\n",nrow(summits),nrow(links),zic_root))
