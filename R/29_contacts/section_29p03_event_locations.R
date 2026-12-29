# 29_contacts/section_29p03_event_locations.R
# Are newly acquired adult H3K27me3 peaks at coding genes or at P7 contact partners?
# Unit    an active adult H2AK119ub gain summit from 29j01, retaining sites without a hit
# Inputs  29j01 joint sites, 29j06 acquired peaks, 03a genes, 29p01–02 P7 fragments
# Outputs 29_contacts/tables/ events_all_annotations.tsv.gz, events_pif_links.tsv.gz and assignment details
# Working directory research/R
# Rscript 29_contacts/section_29p03_event_locations.R

library(data.table)
setDTthreads(1L)
source("29_joint/relative_acquisition.R")
source("shared/intervals.R")
out <- "29_contacts/tables"
genes <- fread("03_regions/tables/all_genes.tsv.gz",na.strings="NA")
sites <- joint_sites("all")
acquired <- fread(file.path(joint_root,"acquired_peaks.tsv"),na.strings="NA")
contacts <- readRDS(file.path(out,"p7_contacts.rds"))
p7 <- contacts[pif_chrom %in% paste0("chr",1:19)]
stopifnot(!anyDuplicated(sites$landmark),!anyDuplicated(genes$gene_id),
          setequal(acquired$landmark,sites[relative_new==TRUE,landmark]))
cat(sprintf("Following %d gains including %d H3K27me3 acquisitions\n",nrow(sites),nrow(acquired)))

# 29p03.1  Distinguish the summit from a broader peak ----
# Any overlap of a coding gene with the whole peak supplied any_body
# in 03a. At the summit we can instead name every overlapping gene.
# Multiple genes at the same position receive independent records.
d <- copy(sites)
point <- d[,.(chrom,start=center,end=center+1L)]
wide <- d[,.(chrom,start=center-2000L,end=center+2001L)]
coding_genes <- genes[gene_type=="protein_coding"]
stopifnot(all(d$any_body==overlaps_bed(d,coding_genes)))
hit <- GenomicRanges::findOverlaps(as_bed_ranges(point),as_bed_ranges(genes),ignore.strand=TRUE)
body_genes <- genes[S4Vectors::subjectHits(hit)]
body_genes[,landmark:=d$landmark[S4Vectors::queryHits(hit)]]
collapse_names <- function(values) paste(sort(values,method="radix"),collapse=",")
labels <- body_genes[,.(all_name=collapse_names(unique(name)),
                       all_gene_type=collapse_names(unique(gene_type)),
                       coding_body_names=collapse_names(name[gene_type=="protein_coding"])),
                     by=landmark]
d[,c("all_name","all_gene_type","coding_body_names"):=list("","","")]
d[labels,on="landmark",c("all_name","all_gene_type","coding_body_names"):=
     .(i.all_name,i.all_gene_type,i.coding_body_names)]
d[,coding:=nzchar(coding_body_names)]
d[,noncoding_only:=!coding & nzchar(all_name)]
d[,lnc:=grepl("lincRNA",all_gene_type,fixed=TRUE)]
d[,outside:=!nzchar(all_name)]
stopifnot(all(d$coding+ d$noncoding_only + d$outside==1L))
coding_names <- acquired$body_names[match(d[relative_new==TRUE,landmark],acquired$landmark)]
coding_names[is.na(coding_names)] <- ""
stopifnot(identical(coding_names,d[relative_new==TRUE,coding_body_names]))
print(d[,.N,by=.(any_body,coding,noncoding_only,outside)])
fwrite(body_genes,file.path(out,"summit_to_gene.tsv.gz"),sep="\t",na="NA")

# 29p03.2  Find the closest transcriptional start of any gene ----
# The two candidates straddle the insertion point in ascending TSS
# and versioned gene ID order. Equal distances go to the one on the
# left. An exact hit selects the first ID at that TSS.
nearest <- function(chr) {
  reference <- genes[chrom==chr][order(tss,gene_id)]
  query <- d[chrom==chr,.(landmark,center,tss_dist)]
  before <- findInterval(query$center,reference$tss,left.open=TRUE)
  left <- pmax(1L,before)
  right <- pmin(nrow(reference),before+1L)
  left_gap <- abs(query$center-reference$tss[left])
  right_gap <- abs(query$center-reference$tss[right])
  index <- ifelse(left_gap<=right_gap,left,right)
  stopifnot(all(query$tss_dist==pmin(left_gap,right_gap)))
  data.table(query,gene_id=reference$gene_id[index],nearest_name=reference$name[index],
             nearest_type=reference$gene_type[index],nearest_tss=reference$tss[index],
             equal_distance=left!=right & left_gap==right_gap)
}
closest <- rbindlist(lapply(unique(d$chrom),nearest))
d[closest,on="landmark",c("nearest_name","nearest_type"):=.(i.nearest_name,i.nearest_type)]
d[,promoter:=tss_dist<=2000L]
d[,lnc_tss:=promoter & nearest_type=="lincRNA"]
d[,nc_tss:=promoter & nearest_type!="protein_coding"]
fwrite(closest,file.path(out,"nearest_gene.tsv.gz"),sep="\t")
print(d[chrom=="chr9" & relative_new==TRUE,
        .(landmark,center,all_name,nearest_name,tss_dist,promoter)])

# 29p03.3  Intersect the same summit and a 4,001 bp sensitivity window with P7 ----
# A single bait or PIF can have many partners. Boolean coverage only
# needs the distinct fragments. Keep the pair IDs for a separate tally.
baits <- unique(p7[,.(chrom=bait_chrom,start=bait_start,end=bait_end)])
all_pifs <- p7[,.(chrom=pif_chrom,start=pif_start,end=pif_end)]
pifs <- unique(all_pifs)
active_pifs <- unique(all_pifs[p7$active])
d[,bait:=overlaps_bed(point,baits)]
d[,pif:=overlaps_bed(point,pifs)]
d[,active_pif:=overlaps_bed(point,active_pifs)]
d[,pif_or_bait:=pif | bait]
d[,bait_window:=overlaps_bed(wide,baits)]
d[,pif_window:=overlaps_bed(wide,pifs)]
d[,active_pif_window:=overlaps_bed(wide,active_pifs)]
stopifnot(!any(d$bait & d$pif),all(!d$active_pif | d$pif),all(!d$pif | d$pif_window))
print(d[,.(n=.N,new_me3=sum(relative_new)),by=.(bait,pif,active_pif)])
# A link is one summit–interaction combination. Sort partner fragments
# by start and use workbook order when several interactions share it.
event_links <- function(regions,width_bp) {
  matches <- GenomicRanges::findOverlaps(as_bed_ranges(regions),as_bed_ranges(all_pifs),ignore.strand=TRUE)
  pairs <- data.table(i=S4Vectors::queryHits(matches),j=S4Vectors::subjectHits(matches))
  pairs[,chrom:=d$chrom[i]]
  pairs[,start:=all_pifs$start[j]]
  setorder(pairs,chrom,i,start,j)
  sites_hit <- d[pairs$i,.(landmark,relative_new,center,chrom,held)]
  partners <- p7[pairs$j,.(interaction_ID,bait_position,PIF_position,active,
                           interaction_absolute_distance,bait_ensembl_transcript_name)]
  cbind(sites_hit,partners,width=width_bp)
}
links <- rbind(event_links(point,1L),event_links(wide,4001L))
stopifnot(!anyDuplicated(links[,.(landmark,interaction_ID,width)]),
          setequal(links[width==1L,landmark],d[pif==TRUE,landmark]))
print(links[,.(pairs=.N,summits=uniqueN(landmark),baits=uniqueN(bait_position)),by=.(width,active)])
fwrite(links,file.path(out,"events_pif_links.tsv.gz"),sep="\t",na="NA")
flags <- c("coding","noncoding_only","outside","lnc","promoter","nc_tss","lnc_tss",
           "bait","pif","active_pif","pif_or_bait","pif_window","active_pif_window")
fields <- c("landmark","chrom","center","relative_new","early","k36","all_name","all_gene_type",
            "nearest_name","nearest_type","tss_dist","coding_body_names","tss_dist_coding",flags)
# An unannotated body is an empty unquoted field. The RING1B analysis
# imports that field as missing. Do not write a quoted empty string.
table_out <- d[,..fields]
for (field in names(table_out)[vapply(table_out,is.character,TRUE)])
  stopifnot(!any(grepl("[\t\r\n]",table_out[[field]])))
fwrite(table_out,file.path(out,"events_all_annotations.tsv.gz"),sep="\t",na="NA",quote=FALSE)
cat("Saved site annotations and their P7 links in",out,"\n")
