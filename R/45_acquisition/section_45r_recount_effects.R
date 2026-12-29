# 45_acquisition/section_45r_recount_effects.R
# Does counting without the older fraction grid change trajectory effects?
# Unit: a direct-count window and a named control or mutant pool.
# Inputs: 45q bins, raw BED masks, BSgenome, 45a,c,o,p tables.
# Outputs: 45_acquisition/tables/{windows_checked,age_checks,matched_checks,
# direct_support_changes}.tsv
# Working directory: research/R
# Rscript 45_acquisition/section_45r_recount_effects.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/direct_windows.R")
source("shared/intervals.R")
source("shared/age_effects.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
mariner <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
mask_paths <- c(file.path(mariner,c("tads/cre_artifact_blacklist.bed","abc/reference/mm10_merged_blacklist.bed")),
                file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2/mm10_gaps.bed"))
pools <- dna_pools()
genome <- BSgenome.Mmusculus.UCSC.mm10::Mmusculus
autosomes <- paste0("chr",1:19)
molecules <- c("total","mc","hmc")
data.table::setDTthreads(1L)
exclusions <- bind_rows(lapply(mask_paths,function(p) data.table::fread(p,select=1:3,header=FALSE,
                                 col.names=c("chrom","start","end"),data.table=FALSE)))

# 1. Make an independent inclusion decision from the literal BED files and
# the sequence at every occupied 500 bp tile. Archive both supports.
summaries <- changes <- selected <- list()
for (chr in autosomes) {
  x <- read_direct_windows(chr)
  grid <- data.frame(chrom=chr,start=x$start,end=x$start+500L)
  sequence <- Biostrings::Views(genome[[chr]],start=grid$start+1L,end=grid$end)
  clean <- !overlaps_bed(grid,exclusions[exclusions$chrom==chr, ]) &
           Biostrings::letterFrequency(sequence,"N")[,1]==0
  previous <- readRDS(file.path("45_acquisition/tiles",paste0(chr,".rds")))
  j <- match(previous$start,x$start)
  delta <- x$n[j]-previous$n
  stopifnot(!anyNA(j),min(delta)>=0,all(clean[j]==previous$clean))
  same <- which(delta==0)
  difference <- max(abs(x$rates[j[same], ]-as.matrix(previous[same,colnames(x$rates)])))
  stopifnot(difference<1e-5)
  primary <- clean & x$n>=5L
  summaries[[chr]] <- data.frame(chrom=chr,bins=nrow(grid),direct_grid=sum(x$n),original_grid=sum(previous$n),
     extra_windows=nrow(grid)-nrow(previous),more_sites=sum(delta>0),max_error=difference,
     primary_old=sum(previous$clean & previous$n>=5),direct_eligible=sum(primary))
  original_n <- previous$n[match(grid$start,previous$start)]
  changed <- which(is.na(original_n) | x$n!=original_n)
  changes[[chr]] <- data.frame(grid[changed, ],original=original_n[changed],direct=x$n[changed],
                               eligible=primary[changed])
  selected[[chr]] <- data.frame(grid[primary,c("chrom","start")],x$rates[primary, ])
  cat(chr,sum(primary),"eligible,",length(changed),"different supports\n")
}
support <- bind_rows(summaries)
write_precise(support,file.path(tables,"windows_checked.tsv"))
write_precise(bind_rows(changes),file.path(tables,"direct_support_changes.tsv"))
print(colSums(support[-1]))
sites <- bind_rows(selected)
positions <- paste(sites$chrom,sites$start)
stopifnot(!anyDuplicated(positions))

# 2. Recover pool IDs from the recorded sample labels without relying on
# their expected column order. Discovery selects only controls of both sexes.
pool_number <- function(age,genotype,sex,half) {
  pair <- which(pools$stage==age & pools$condition==genotype & pools$sex==sex)
  choose <- if (age=="P12") endsWith(pools$sample_id[pair],paste0("-",half)) else pools$batch[pair]==half
  stopifnot(sum(choose)==1L)
  pair[choose]-1L
}
pair_id <- function(age,gt,half) vapply(c("female","male"),function(sex) pool_number(age,gt,sex,half),0L)
means <- function(values) {
  c(P12=values[2]-values[1],adult=values[4]-values[3],
    interaction=values[4]-values[3]-values[2]+values[1],normal=values[3]-values[1])
}
trajectory <- data.table::fread(file.path(tables,"trajectory_splits.tsv.gz"),data.table=FALSE)
calibration <- read.delim(file.path(tables,"calibrated_splits.tsv"))
weights <- readRDS(file.path(tables,"age_weights.rds"))
# The review checked against the ten- and eleven-digit exchange tables.
# Keep unrounded values in this chapter and recreate these boundaries here.
printed <- function(value,digits) as.numeric(sprintf(paste0("%.",digits,"g"),value))

# 3. Reclassify every direct-count window. Then evaluate the fixed
# calibration weights on the independently measured grid.
age_checks <- matched_checks <- list()
for (e in 1:2) for (a in 1:2) {
  young <- pair_id("P12","control",e)
  old <- pair_id("adult","control",a)
  held <- rbind(pair_id("P12","control",3-e),pair_id("P12","mutant",3-e),
                pair_id("adult","control",3-a),pair_id("adult","mutant",3-a))
  stopifnot(!length(intersect(c(young,old),held)))
  change <- rowMeans(sites[paste0("total",old)]) - rowMeans(sites[paste0("total",young)])
  for (tag in c("gain","loss")) {
    keep <- if (tag=="gain") change>=20 else change<= -20
    expected <- filter(trajectory,panel=="primary",group==paste0(tag,"20"),unit=="tiles",early==e,late==a)
    stopifnot(nrow(expected)==1L)
    row <- data.frame(early=e,late=a,group=tag,n=sum(keep),n_original=expected$tiles)
    for (mark in molecules) {
      mu <- colMeans(sites[keep,paste0(mark,0:15)])
      values <- means(rowMeans(matrix(mu[held+1L],nrow=4L)))
      for (key in names(values)) {
        name <- paste(mark,key,sep="_")
        row[[name]] <- values[[key]]
        row[[paste0(name,"_error")]] <- values[[key]]-printed(expected[[name]],10)
      }
    }
    age_checks[[length(age_checks)+1L]] <- row
    for (sex in c("F","M")) {
      w <- weights[weights$early==e & weights$late==a & weights$arm==tag & weights$held_sex==sex, ]
      ids <- match(paste(w$chrom,w$start),positions)
      j <- if (sex=="F") 1L else 2L
      test <- held[,j]
      stopifnot(!anyNA(ids),!anyDuplicated(ids),all(w$test_early==test[1]),all(w$test_adult==test[3]),
                abs(sum(w$weight)-1)<1e-10)
      target <- calibration[calibration$early==e & calibration$late==a & calibration$held_sex==sex &
                    calibration$arm==tag & calibration$match=="fine" & calibration$model=="quadratic", ]
      stopifnot(nrow(target)==1L)
      matched <- data.frame(early=e,late=a,sex,group=tag,n=nrow(w),age_membership=sum(keep[ids]))
      for (mark in molecules) {
        b <- as.vector(crossprod(w$weight,as.matrix(sites[ids,paste0(mark,test)]))/sum(w$weight))
        values <- c(P12_ctrl=b[1],P12_mut=b[2],adult_ctrl=b[3],adult_mut=b[4],
                    adult=b[4]-b[3],interaction=b[4]-b[3]-b[2]+b[1])
        for (key in names(values)) {
          name <- paste(mark,key,sep="_")
          matched[[name]] <- values[[key]]
          matched[[paste0(name,"_error")]] <- values[[key]]-printed(target[[name]],11)
        }
      }
      matched_checks[[length(matched_checks)+1L]] <- matched
    }
  }
}
for (tag in c("age_checks","matched_checks")) {
  results <- bind_rows(get(tag))
  cat(tag,"maximum error",max(abs(as.matrix(results[grep("_error$",names(results))]))),"\n")
  write_precise(results,file.path(tables,paste0(tag,".tsv")))
}
cat("Direct audit of eligibility and independent age means saved in",tables,"\n")
