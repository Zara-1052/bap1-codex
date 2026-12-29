# 56_mixtures/section_56mx01_strand_profiles.R
# Could different mixtures of mature cells change a measured strand slope?
# Unit: one common CpG in a cell class and the four normal WGBS mice.
# Inputs: 56e class-strand counts, 56h normal positions and counts, 45a roster.
# Outputs: 56_mixtures/tables/atlas_profiles.tsv.gz, atlas_unsupported.tsv,
# profile_sites_<population>.rds and profile_coverage.tsv.gz.
# Working directory: research/R
# Rscript 56_mixtures/section_56mx01_strand_profiles.R

suppressPackageStartupMessages(library(dplyr))
source("56_mixtures/mature_classes.R")
dir.create(mixture_folder,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
panel <- paired_panel()
names_atlas <- reference_twelve()
roster <- read.delim("45_acquisition/tables/libraries.tsv")
wgbs <- paired_calls("WGBS")
populations <- c("both","0","1")
stopifnot(identical(roster$sample_id,dimnames(panel$lab)[[2]]))

# 1. Compare projected slopes on a common scale. The age-specific
# reference appears at the same sites as each class, so later we
# can estimate how the class-specific support changes a slope.
h <- 100*wgbs[,,,"m"]/wgbs[,,,"n"]
young <- (h[,1,]+h[,2,])/2
old <- (h[,3,]+h[,4,])/2
available <- panel$exact & minimum_count(wgbs[,,,"n"])>0
he_gap <- cbind(age7=young[,1]-young[,2],age79=old[,1]-old[,2])
he_mean <- cbind(age7=rowMeans(young),age79=rowMeans(old))
design <- pilot_design(panel$code,panel$shift)
colnames(design) <- shared_features
held <- setNames(lapply(age_screens,function(screen) {
  roles <- pair_roles(screen,roster)
  indices <- c(t(roles$test[c("adult_ctrl","adult_mut"),]))
  m <- panel$lab[,indices,"T"]
  colnames(m) <- adult_levels
  m
}),age_screens)

# 2. Follow granule cells through the gain comparison. A CpG in
# a densely covered class can be absent from a sparse class.
granule <- class_strands("Granule","both")
i <- which(panel_mask(panel,"gain","11") & available & granule$covered)
print(head(data.frame(chrom=panel$chrom[i],pos=panel$pos[i],granule=granule$gap[i],
                      he_gap[i,],A=design[i,"A"])))
fit <- reference_fits(design[i,],cbind(he_gap[i,],Granule=granule$gap[i]),
                   cbind(he_mean[i,],Granule=granule$level[i],held[["11"]][i,]),panel$chrom[i])
print(filter(fit$profile,omit==0))

# 3. Use class-specific positions, then the intersection of each
# class with granule cells, then sites shared across the seven deeper
# classes. Repeat the first two comparisons in separate source halves.
measure_profiles <- function(population) {
  classes <- setNames(lapply(names_atlas,class_strands,half=population),names_atlas)
  gaps <- do.call(cbind,lapply(classes,"[[","gap"))
  levels <- do.call(cbind,lapply(classes,"[[","level"))
  ok <- do.call(cbind,lapply(classes,"[[","covered"))
  results <- selections <- sites <- exclusions <- list()
  for (record in reference_panels(names_atlas,population)) {
    labels <- record$labels
    keep <- available
    if (length(labels)) keep <- keep & rowSums(!ok[,labels,drop=FALSE])==0L
    groups <- if (population=="both" && record$support %in% c("external","per_class"))
                       shared_cases else c("gain","loss")
    for (group in groups) for (screen in age_screens) {
      i <- which(keep & panel_mask(panel,group,screen))
      tags <- data.frame(population,category=record$category,group,support=record$support,split=screen,n=length(i))
      id <- length(selections)+1L
      sites[[id]] <- i
      sizes <- length(i)-tabulate(panel$chrom[i],19L)
      selections[[id]] <- data.frame(tags,minimum_omit=min(sizes),maximum_omit=max(sizes))
      if (length(i)<100L) {
        exclusions[[id]] <- data.frame(tags,reason="under 100")
        next
      }
      gap <- cbind(he_gap[i,],gaps[i,labels,drop=FALSE])
      total <- cbind(he_mean[i,],levels[i,labels,drop=FALSE],held[[screen]][i,])
      fit <- reference_fits(design[i,],gap,total,panel$chrom[i])
      if (is.null(fit)) {
        exclusions[[id]] <- data.frame(tags,reason="weak or insufficient support")
        next
      }
      stopifnot(all(fit$counts[-1]==sizes))
      results[[id]] <- data.frame(tags[rep(1,nrow(fit$profile)),],fit$profile,row.names=NULL)
    }
    cat(population,record$category,record$support,length(selections),"selections\n")
  }
  support <- bind_rows(selections)
  saveRDS(list(sets=support,site=sites),file.path(mixture_folder,paste0("profile_sites_",population,".rds")))
  list(profile=bind_rows(results),support=support,excluded=bind_rows(exclusions))
}
measured <- parallel::mclapply(populations,measure_profiles,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(measured,is.list,TRUE))
if (length(bad)) stop(populations[bad[1]]," ",measured[[bad[1]]])
profiles <- bind_rows(lapply(measured,"[[","profile"))
coverage <- bind_rows(lapply(measured,"[[","support"))
missing <- bind_rows(lapply(measured,"[[","excluded"))
if (!nrow(missing)) missing <- data.frame(coverage[0,c(profile_keys,"split","n")],reason=character())
stopifnot(!anyDuplicated(profiles[c(profile_keys,"split","outcome","omit")]))
write_precise(profiles,file.path(mixture_folder,"atlas_profiles.tsv.gz"))
write_precise(coverage,file.path(mixture_folder,"profile_coverage.tsv.gz"))
write_precise(missing,file.path(mixture_folder,"atlas_unsupported.tsv"))
cat(nrow(profiles),"measurements and",nrow(missing),"unsupported fits in",mixture_folder,"\n")
