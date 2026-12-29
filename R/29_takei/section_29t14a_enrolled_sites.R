# 29_takei/section_29t14a_enrolled_sites.R
# Can we connect a single 4,001 bp H2AK119ub gain window to an image region?
# Unit    One summit, its genomic image bin and its early and adult sample counts.
# Inputs  29i and 29j primary summits, 29v visibility, 29c12 counts, 29k36
#         six-pair exposure, and the 29t02–11 images and regional profile.
# Outputs 29_takei/tables/transfer/ sites_{median,fraction}.rds,
#         enrollment and selected rows, library and count tables.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t14a_enrolled_sites.R

library(data.table)
setDTthreads(1L)
source("29_takei/site_profiles.R")
out <- transfer
d <- regional_sites("primary","center")
visibility <- as.data.table(tsv_decimal("29_visibility/tables/visibility_summit.tsv.gz",
                                       c("landmark","fraction","usable180")))
needed <- unique(c(local_joint,local_targets))
stopifnot(!anyDuplicated(d$landmark),!anyDuplicated(visibility$landmark))

# 29t14a.1  Require the full assessment interval to lie inside one bin ----
# A center on a 200 kb boundary cannot represent the local mean 2 kb
# to either side with a single regional image measurement. Preserve
# its original classification and the precise reason for exclusion.
full <- k36_panels(d,six=TRUE)$k36me2
d[,k36me2_d:=ordered_mean(full[,2L,]-full[,1L,])]
d[,bin_id:=paste0(chrom,"-g",center%/%200000L)]
d[,whole:=(center-2000L)%/%200000L==(center+2000L)%/%200000L]
d[,early_me3_d:=e_me3_d]
# The two summit columns are stored as float32. Preserve that
# subtraction precision before casting responses to model doubles.
d[,age_interaction:=float32(me3_d-e_me3_d)]
d[,rna_d:=rna_cov_change]
i <- match(d$landmark,visibility$landmark)
d[,fraction:=visibility$fraction[i]]
d[,usable180:=visibility$usable180[i]]
print(head(d[whole==FALSE,.(landmark,chrom,center,bin_id,relative_new)]))

# 29t14a.2  Use the same complete genomic rows for both image profiles ----
# Each image may occur at several summits. Mark the single summit
# with greatest control acetylation, breaking ties at the lower center.
cohort <- list()
for (mode in c("median","fraction")) {
  region <- supported_regions(mode)
  i <- match(d$bin_id,region$bin_id)
  r <- region[i,c("start","end","chrom","hidden","P7","P21","P21_ac","P21_k36",region_images),with=FALSE]
  setnames(r,c("start","end","chrom","P7","P21","P21_ac","P21_k36"),
           c("block_start","block_end","block_chrom","b7","b21","b21_ac","b21_K36"))
  joined <- cbind(d,r)
  complete <- complete.cases(joined[,needed,with=FALSE])
  allowed <- d$whole & !is.na(i) & complete
  x <- joined[allowed]
  stopifnot(all(x$chrom==x$block_chrom),all(x$center-2000L>=x$block_start),
            all(x$center+2001L<=x$block_end),!anyDuplicated(x$landmark))
  ranking <- order(-x$ac_c,x$center,method="radix")
  one <- ranking[!duplicated(x$bin_id[ranking])]
  selection <- joined[,.(landmark,chrom,center,bin_id,ac_c,relative_new,cross,GT1,whole)]
  selection[,has_image:=!is.na(i)]
  selection[,complete_covariates:=complete]
  selection[,eligible:=allowed]
  selection[,representative:=landmark %in% x$landmark[one]]
  selection[,representative_order:=match(landmark,x$landmark[one])]
  print(selection[,.N,by=.(whole,has_image,complete_covariates,eligible,representative)])
  cat(mode,nrow(x),"eligible sites and",length(one),"regions, new peaks",
      sum(x$relative_new),sum(x$relative_new[one]),"\n")
  cohort[[mode]] <- x$landmark
  fields <- unique(c("landmark","bin_id","chrom","center","held","whole","block_start","block_end",
              events,"me3_a_c","me3_b_c","n_ac_c","n_ub_c","e_me3_d",needed,region_images))
  saveRDS(list(all=x[,..fields],representative=one),file.path(out,paste0("sites_",mode,".rds")))
  write_precise(selection,file.path(out,paste0("site_enrollment_",mode,".tsv")))
}
stopifnot(identical(cohort$median,cohort$fraction))

# 29t14a.3  Assemble independent library counts from the retained templates ----
# Select the local 4,001 bp window at each summit. Both modes require
# minimum mate MAPQ 30. The second counts each pair of endpoints once.
# Express regions in fragments per million eligible autosomal fragments.
sites <- image_sites("median","all")
early <- fragment_panel("early",sites)
adult <- fragment_panel("adult",sites)
libraries <- rbind(early$depth,adult$depth)
print(libraries[,.(key,condition,rep,map30,unique)])
measured <- list()
for (method in c("map30","unique")) {
  a <- window_counts(early,method,"local")$raw
  b <- window_counts(adult,method,"local")$raw
  raw <- cbind(a,b)
  stopifnot(identical(colnames(raw),libraries$key),identical(rownames(raw),sites$landmark))
  measured[[method]] <- sweep(raw*1e6,2L,libraries[[method]],"/")
}
write_precise(libraries,file.path(out,"site_libraries.tsv"))
saveRDS(measured,file.path(out,"site_counts.rds"))
cat("Saved site eligibility, representatives and all 16 H3K27me3 samples in",out,"\n")
