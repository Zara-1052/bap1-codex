# 87_activity_precision/peak_predictors.R
# Compare full-peak and band-specific changes without the earlier
# large-change cutoffs. Keep levels in both models of a comparison.
source("87_activity_precision/date_measurements.R")
all_assays <- c(primary_assays,adult_k4="K4",adult_k27="K27",
                adult_k36me2="K36",adult_z="Z",adult_ring="R1B")
focal <- c("U","A","O")
other_marks <- c("K4","K27","K36","Z","R1B","u","a")

# Each collection has the same weight. For every mark return the
# midpoint and mutant minus control difference of the mean library logs.
summarize_marks <- function(d,meta,zone) {
  output <- list()
  for (arm in sort(unique(meta$arm),method="radix")) {
    m <- meta[meta$arm==arm, ]
    values <- log_measurements(d,m)
    by_date <- lapply(sort(unique(m$collection)),function(day) {
      mean_group <- function(gt) {
        i <- which(m$gt==gt & m$collection==day)
        stopifnot(length(i)>0L)
        Reduce("+",lapply(i,function(j) values[,j]))/length(i)
      }
      cbind(ctrl=mean_group("ctrl"),mut=mean_group("mut"))
    })
    mu <- Reduce("+",by_date)/length(by_date)
    name <- paste(m$label[1],zone,sep="_")
    output[[paste0(name,"_level")]] <- .5*(mu[,1]+mu[,2])
    output[[name]] <- mu[,2]-mu[,1]
  }
  as.data.frame(output)
}
# Create paired predictor sets for one outcome. 'same' removes only
# measurements in the DNA band, 'others' only the other two bands.
band_terms <- function(target,zone,controls) {
  at <- function(areas,marks) unlist(lapply(areas,function(area) paste(marks,area,sep="_")))
  level <- paste0(at(band_labels,focal),"_level")
  base <- c(controls,level)
  all <- at(band_labels,focal)
  extras <- as.vector(rbind(at(band_labels,other_marks),paste0(at(band_labels,other_marks),"_level")))
  cac <- paste0("CAC_",band_labels)
  groups <- list(U="U",activity=c("A","O"))
  omit <- list(all=band_labels,same=zone,others=setdiff(band_labels,zone))
  # Declare all models first. Only then test on other chromosomes.
  specifications <- list(
    whole=list(baseline=c(controls,paste0(at("full",focal),"_level")),bands="full",remove=list(all="full")),
    bands=list(baseline=base,bands=band_labels,remove=omit),
    other_marks=list(baseline=c(base,extras),bands=band_labels,remove=omit),
    other_marks_CAC=list(baseline=c(base,extras,cac),bands=band_labels,remove=omit["all"]))
  pair <- function(model,block,position,lower,upper) data.frame(target,model,block,position,lower,upper)
  models <- tests <- list()
  for (name in names(specifications)) {
    use <- specifications[[name]]
    keep <- at(use$bands,focal)
    models[[name]] <- c(use$baseline,keep)
    for (block in names(groups)) for (location in names(use$remove)) {
      id <- paste(name,"without",block,location,sep="_")
      remove <- at(use$remove[[location]],groups[[block]])
      models[[id]] <- c(use$baseline,setdiff(keep,remove))
      tests[[id]] <- pair(name,block,location,id,name)
    }
  }
  # Separate pooled CAC, individual activity marks, and remaining
  # whole-peak information after all three bands are present.
  tests$CAC <- pair("other_marks","CAC","all","other_marks","other_marks_CAC")
  for (mark in c("A","O")) {
    id <- paste0("bands_without_",mark)
    models[[id]] <- c(base,setdiff(all,paste(mark,zone,sep="_")))
    tests[[id]] <- pair("bands",mark,"same",id,"bands")
  }
  for (block in names(groups)) {
    id <- paste0("plus_whole_",block)
    full <- paste0(groups[[block]],"_full")
    models[[id]] <- c(base,all,as.vector(rbind(full,paste0(full,"_level"))))
    tests[[id]] <- pair("bands",paste0("full_",block),"extra","bands",id)
  }
  # In this last comparison neither set contains the other. Subtract
  # the score without local information from the score with only local
  # information for that block. All other blocks remain present.
  for (name in c("bands","other_marks")) for (block in names(groups)) {
    id <- paste(name,"without",block,sep="_")
    tests[[paste0(id,"_contrast")]] <- pair(name,block,"same_minus_others",
                            paste0(id,"_same"),paste0(id,"_others"))
  }
  stopifnot(!any(vapply(models,anyDuplicated,1L)>0))
  list(models=models,tests=dplyr::bind_rows(tests))
}
