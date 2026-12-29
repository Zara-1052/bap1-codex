# 45_acquisition/section_45u_early_summits.R
# Is chromatin gain at early-only RING1B summits confined to promoters?
# Unit: a RING1B summit in a particular control split at the 30% cutoff.
# Inputs: 42d atlas, 44l chromatin, 45f sequence context and 46k/p summit measurements.
# Outputs: 45_acquisition/tables/{ring_early_only.rds,summit_groups.tsv,summit_distance.tsv}
# Working directory: research/R
# Rscript 45_acquisition/section_45u_early_summits.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/nearest_element.R")
source("shared/precision.R")
source("shared/decimal_input.R")
tables <- "45_acquisition/tables"
peaks <- readRDS("44_valleys/tables/chromatin_per_peak.rds")
sites <- readRDS("46_ring_dna/tables/properties.rds")
labels <- readRDS(file.path(tables,"summit_context.rds"))
normal <- tsv_decimal("46_ring_dna/tables/normal_features.tsv.gz")
marks <- c(k4="H3K4me3_late",atac="ATAC_late",k27="H3K27me3_late",ac="H3K27ac_late",
           ring="ring",extra="ring_extra",ac12="H3K27ac_early",k27_12="H3K27me3_early")
data.table::setDTthreads(1L)

# 1. Several discovery splits can point to the same measured site.
# Use its original RING1B panel row, never just the summit coordinate.
ring <- which(sites$panel=="ring")
index <- ring[match(peaks$row,sites$row[ring])]
stopifnot(!anyDuplicated(sites$row[ring]),all(peaks$center==sites$center[index]),
          all(peaks$chrom==sites$chrom[index]),all(normal$center==sites$center),
          all(labels$center==sites$center),all(labels$index==seq_len(nrow(sites))-1L))
x <- peaks %>% select(panel,row,chrom,center,nearest_name,group,early,late,DNA,
                 ub_direction,ac_direction,atac_direction,me3_direction,ctrl_ac,young_ac)
x$source_index <- index-1L
for (mark in names(marks)) {
  prefix <- paste0("unique_",marks[[mark]],"_near_")
  x[[paste0(mark,"_d")]] <- peaks[[paste0(prefix,"rate_change")]]
  x[[paste0(mark,"_sep")]] <- peaks[[paste0(prefix,"rate_min_gap")]]
  x[[paste0(mark,"_f")]] <- peaks[[paste0(prefix,"flank_change")]]
}
context <- c("cpg","gc","visible_500","near_adult_ub_d","near_P12_ub_d","near_adult_z_d","near_adult_zac_d",
             "near_adult_zub_d","near_adult_k36me2_d","near_adult_gst_d")
profiles <- c("P10","P14","P20","P21","P7","Laas","Zhao")
x <- bind_cols(x,sites[index,context],normal[index,profiles])

# 2. Use the complementary DNA pools. An age interaction subtracts
# the P12 genotype difference from the adult difference, in points.
for (age in c("P12","adult")) {
  split <- if (age=="P12") x$early else x$late
  for (mark in c("mc","hmc","total")) for (type in c("c","d")) {
    base <- paste("core",age,mark,sep="_")
    first <- sites[[paste(base,"B1",type,sep="_")]][index]
    second <- sites[[paste(base,"B2",type,sep="_")]][index]
    field <- paste(if (age=="P12") "e" else "a",mark,type,sep="_")
    x[[field]] <- ifelse(split==1L,second,first)
  }
}
stopifnot(all(x$a_total_d==x$DNA))
x <- x %>% mutate(normal=a_total_c-e_total_c,interaction=a_total_d-e_total_d,mut_age=normal+interaction)

# 3. Exclude bases within 2 kb of any annotated or CAGE start or
# island. The nearest atlas center within 500 bp marks overlap between
# the 501 bp element and the summit neighborhood in this analysis.
location <- labels[index, ] %>% select(-chrom,-center,-index,-start,-end) %>% rename(DNA_repeat=DNA)
atlas <- nearest_element(x,atlas_activity())
positions <- bind_cols(x,location,atlas) %>%
  mutate(distal=any_tss>2000 & island_unmasked>2000 & island>2000,down5=DNA< -5,
         k4_positive=k4_d>0,k4_strict=k4_sep>0,atac_positive=atac_d>0,
         both_positive=k4_positive & atac_positive,joint=both_positive & down5,
         atlas_overlap=cre_distance<=500,normal_ac_down=Zhao<0,island_overlap=island_unmasked==0)
print(positions %>% filter(group=="R_gain",early==1,late==1) %>% count(distal,atlas_overlap,joint))
print(head(positions %>% filter(distal,joint) %>%
             select(chrom,center,early,late,DNA,k4_d,atac_d,any_tss,cre_distance)))
saveRDS(positions,file.path(tables,"ring_early_only.rds"))

# 4. Ask whether the signs persist after excluding potential promoters,
# genes or repeats. Restrict the atlas means to actual overlaps.
distances <- c("gene_start","coding_start","transcript_start","refseq_start","curated_start","cage",
      "cage_cerebellum","cage_young","cage_embryo","cage_late","any_tss","island","island_unmasked",
      "exon","coding_body","all_body","repeats","SINE","LINE","LTR")
decisions <- c("down5","k4_positive","k4_strict","atac_positive","both_positive","joint","distal",
               "atlas_overlap","normal_ac_down","island_overlap")
values <- c("DNA","normal","interaction","mut_age","e_total_c","a_total_c","a_mc_d","a_hmc_d",
            context,"P10","P14","P20","Zhao","Laas",outer(names(marks),c("_d","_f"),paste0))
atlas_fields <- grep("^cre_P(04|07|14|63)_",names(positions),value=TRUE)
summaries <- counts <- list()
for (g in split(positions,paste(positions$group,positions$early,positions$late))) {
  tag <- g[1,c("group","early","late")]
  for (field in distances) {
    distance <- g[[field]]
    stopifnot(all(distance>=0))
    row <- data.frame(tag,feature=field,n=nrow(g),median_bp=median(distance))
    for (radius in c(0,250,500,1000,2000,5000)) row[[paste0("within",radius)]] <- sum(distance<=radius)
    counts[[length(counts)+1L]] <- row
  }
  tests <- with(g,list(all=!is.na(row),distal=distal,inner=any_tss<=500,over2kb=any_tss>2000,
      over5kb=any_tss>5000,no_exon=distal & exon>500,intergenic=distal & all_body>0,
      inside_gene=distal & all_body==0,no_repeat=distal & repeats>250,visible=distal & visible_500>.8,
      atlas=atlas_overlap,atlas_distal=atlas_overlap & distal,no_atlas=!atlas_overlap,
      k4_strict=k4_strict,ub_gain=ub_direction=="gain"))
  for (what in names(tests)) {
    q <- g[tests[[what]], ]
    if (!nrow(q)) next
    a <- q[q$atlas_overlap, ]
    sizes <- setNames(as.list(colSums(q[decisions])),paste0("n_",decisions))
    means <- colMeans(q[values])
    stopifnot(all(is.finite(means)))
    summaries[[length(summaries)+1L]] <- data.frame(tag,subset=what,n=nrow(q),n_all=nrow(g),
      n_chr=n_distinct(q$chrom),cre_distinct=n_distinct(a$cre_order),sizes,
      as.list(means),as.list(colMeans(a[atlas_fields])),check.names=FALSE)
  }
}
result <- bind_rows(summaries)
print(result %>% filter(early==1,late==1,subset %in% c("all","distal","inner","no_exon")) %>%
      select(group,subset,n,n_joint,n_atlas_overlap,DNA,k4_d,atac_d))
write_precise(result,file.path(tables,"summit_groups.tsv"))
write_precise(bind_rows(counts),file.path(tables,"summit_distance.tsv"))
cat(nrow(positions),"summit assignments and distance summaries saved in",tables,"\n")
