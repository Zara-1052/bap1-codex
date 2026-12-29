# 29_me1_prediction/section_29mp09_example_intervals.R
# Which sites could underlie the earlier gene examples when the exact upstream interval is unspecified?
# Unit    one adult H2AK119ub gain and all overlapping P7 partners of a specified locus
# Inputs  03a vM25 genes, 29j01 broad and active sites and 29p01 promoter capture
# Outputs 29_me1_prediction/tables/ paper_site_candidates.tsv, candidate exclusions and paper_site_contacts.tsv
# From research/R in mariner_env run
# Rscript 29_me1_prediction/section_29mp09_example_intervals.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
out <- "29_me1_prediction/tables"
# The upstream exclusion uses all biotypes, including
# noncoding genes. Only the four named loci require coding.
genes <- fread("03_regions/tables/all_genes.tsv.gz",na.strings="NA")
stopifnot(any(genes$gene_type!="protein_coding"))
sites <- readRDS("29_joint/tables/broad_relative.rds")[direction=="gain"]
active <- readRDS("29_joint/tables/matched_relative.rds")
contacts <- readRDS("29_contacts/tables/p7_contacts.rds")
locus_names <- c("Rims1","Mctp1","Lsamp","Zbtb20")
selected <- genes[name %in% locus_names & gene_type=="protein_coding"]
stopifnot(nrow(selected)==4L,!anyDuplicated(selected$name))
print(selected[,.(name,chrom,strand,start,end,tss)])

# 29mp09.1  Use every plausible summit without selecting on the me3 response ----
# Lsamp and Zbtb20 use the transcribed gene body. The two
# upstream examples use −500 kb to the base before the gene
# start, with the direction reversed for a minus-strand gene.
examples <- partners <- list()
for (i in seq_len(nrow(selected))) {
  gene <- selected[i]
  z <- sites[chrom==gene$chrom]
  body <- gene$name %in% c("Lsamp","Zbtb20")
  orientation <- if (gene$strand=="+") 1L else -1L
  z[,to_tss:=orientation*(center-gene$tss)]
  x <- if (body) z[center>=gene$start & center<gene$end] else z[to_tss>= -500000L & to_tss<0L]
  point <- x[,.(chrom,start=center,end=center+1L)]
  local <- centered_region(x,2000L)
  x[,locus:=gene$name]
  x[,locus_tss:=gene$tss]
  x[,locus_context:=if (body) "body" else "upstream"]
  x[,intergenic:=touching(point,genes)==0L]
  x[,intergenic4k:=touching(local,genes)==0L]
  x[,outside_coding:=touching(point,genes[gene_type=="protein_coding"])==0L]
  x[,candidate:=epi_ac & (body | intergenic)]
  x[,primary:=landmark %in% active$landmark]
  x[,nearest_start_of_locus:=tss_dist==abs(to_tss)]
  x[,nearest_coding_start_of_locus:=tss_dist_coding==abs(to_tss)]

  # 29mp09.2  Check every P7 bait that contains this single start ----
  # A 4 kb overlap is weaker location evidence than the summit
  # itself lying in the partner fragment. Neither establishes
  # that an adult Bap1 effect acts through this specific contact.
  links <- contacts[bait_chrom==gene$chrom & bait_start<=gene$tss & bait_end>gene$tss]
  regions <- links[,.(chrom=pif_chrom,start=pif_start,end=pif_end)]
  x[,normal_partner:=touching(point,regions)>0L]
  x[,normal_active_partner:=touching(point,regions[which(links$active)])>0L]
  x[,normal_partner_region:=touching(local,regions)>0L]
  if (nrow(regions)) {
    hits <- matches(local,regions)
    if (nrow(hits)) partners[[gene$name]] <- cbind(x[hits$i,.(landmark,chrom,center,locus,locus_tss)],
        links[hits$j,.(interaction_ID,bait_position,PIF_position,active,bait_ensembl_transcript_name)])
  }
  examples[[gene$name]] <- x
}

# 29mp09.3  Carry the previously chosen joint cut points into this list ----
d <- rbindlist(examples)[order(locus,center)]
d[,upper_early_lower_K36:=early==3L & k36==1L]
q <- d[primary==TRUE]
j <- match(q$landmark,active$landmark)
stopifnot(!anyDuplicated(d$landmark),!anyNA(j),all(q$early==active$early[j] & q$k36==active$k36[j]),
     all(q$relative_new==active$relative_new[j]),max(abs(q$ref_mut-active$ref_mut[j]))<1e-10,
     max(abs(q$ref_ctrl-active$ref_ctrl[j]))<1e-10)
print(d[,.(n=.N,selected=sum(candidate),active=sum(primary),p7=sum(normal_partner_region)),by=locus])
fields <- c("locus","locus_context","locus_tss","to_tss","landmark","chrom","start","end","center",
  "candidate","primary","epi_ac","ac_loss","wt_active_enh","intergenic","intergenic4k","outside_coding",
  "tss_dist","tss_dist_coding","nearest_start_of_locus","nearest_coding_start_of_locus","normal_partner",
  "normal_active_partner","normal_partner_region","Fold","FDR","epi_me3","epi_me3_mut","me3_gain","relative_new",
  "cross","upper_early_lower_K36","e_me3_d","me3_d","ref_ctrl","ref_mut","k36me2_d","k36me3_d","ac_d",
  "ub_d","k27me1_d","atac_d","ring_d","pc_d","mc_d","hmc_d","sum_d","ext_ac_P60")
write_precise(d[,..fields],file.path(out,"paper_site_candidates.tsv"))
write_precise(d[candidate==FALSE,.(locus,landmark,epi_ac,intergenic,locus_context)],file.path(out,"excluded_candidates.tsv"))
write_precise(rbindlist(partners),file.path(out,"paper_site_contacts.tsv"))
cat("Saved",nrow(d),"site records and",sum(d$candidate),"candidates in",out,"\n")
