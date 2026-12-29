# 29_contacts/section_29p09_library_benchmark.R
# Do independently chosen P7 links recover the laboratory O/E values at known promoter bins?
# Unit    one age, library, normalization, width and ordered bin pair shared with 32i
# Inputs  29p07–08 partner and laboratory measures, 32g annotated genes and 32i arrays
# Outputs 29_contacts/tables/ pif_verified_{training,holdout}.tsv and pair identities
# Working directory research/R
# Rscript 29_contacts/section_29p09_library_benchmark.R

library(data.table)
setDTthreads(1L)
source("29_contacts/contact_grid.R")
sites <- readRDS(file.path(p7_tables,"pif_sites.rds"))
genes <- readRDS(file.path(lab_maps,"annotated_genes.rds"))
directory <- file.path(lab_maps,"contacts")

# 29p09.1  Join by physical bait coordinate ----
# The earlier promoter study used a different gene screen. Select
# the first corresponding row of a shared 5 kb bin, even if its
# representative gene symbol differs from the P7 assignment.
genes[,row_index:=seq_len(.N),by=chrom]
position <- unique(genes[,.(chrom,bait=tbin,row_index,name)],by=c("chrom","bait"))
geometry <- unique(sites[,.(key,chrom,bait,partner,scope)])
matched <- position[geometry,on=.(chrom,bait)]
matched[,offset:=partner-bait]
stopifnot(!anyDuplicated(matched$key),all(abs(matched$offset)<=200L))
print(matched[is.na(row_index)])
fwrite(matched,file.path(p7_tables,"pif_benchmark_keys.tsv.gz"),sep="\t",na="NA")

# 29p09.2  Compare the center and the 3 × 3 estimate separately ----
# Profile indexing follows the signed distance. The older promoter
# matrices round after the additions in single precision. 29p08 keeps
# double precision and reads a ten-digit expectation.
for (group in c("training","holdout")) {
  pairs <- matched[scope==group]
  valid <- pairs[!is.na(row_index)]
  values <- readRDS(file.path(p7_tables,paste0("pif_contacts_",group,".rds")))
  agreements <- list()
  for (stage in age_levels) for (scheme in map_schemes) {
    observed <- values[age==stage & method==scheme]
    lookup <- paste(observed$key,observed$sample)
    stopifnot(!anyDuplicated(lookup))
    for (width in c(1L,3L)) {
      feature <- if (width==1L) "central" else "oe"
      differences <- list()
      for (chr in unique(valid$chrom)) {
        here <- valid[chrom==chr]
        profile <- read_promoter_profiles(directory,stage,scheme,width,chr)
        stopifnot(identical(dimnames(profile)[[3]],contact_samples),
                  all(dimnames(profile)[[1]][here$row_index]==here$name))
        id <- rep(here$key,each=6L)
        sample <- rep(contact_samples,nrow(here))
        index <- match(paste(id,sample),lookup)
        idx <- cbind(rep(here$row_index,each=6L),rep(here$offset+201L,each=6L),
                     rep(1:6,nrow(here)))
        old <- profile[idx]
        new <- observed[[feature]][index]
        error <- abs(new-old)
        if (anyNA(error) || any(error>1e-8+2e-6*abs(new))) {
          print(head(data.table(id,sample,old,new,error)[is.na(error) | error>1e-8+2e-6*abs(new)]))
          stop("Discordant promoter contacts")
        }
        worst <- which.max(error)
        differences[[chr]] <- data.table(chrom=chr,n_pairs=nrow(here),n_values=length(error),
                           pair=id[worst],sample=sample[worst],max_absolute_difference=error[worst])
      }
      agreements[[paste(stage,scheme,width)]] <- cbind(age=stage,method=scheme,span=width,rbindlist(differences))
    }
  }
  by_chr <- rbindlist(agreements)
  summary <- by_chr[,.(matched=sum(n_pairs),total=nrow(pairs),
                       max_absolute_difference=max(max_absolute_difference)),by=.(age,method,span)]
  print(summary)
  write_precise(by_chr,file.path(p7_tables,paste0("pif_benchmark_",group,".tsv")))
  write_precise(summary,file.path(p7_tables,paste0("pif_verified_",group,".tsv")))
  cat("Saved shared promoter checks for",group,"in",p7_tables,"\n")
}
