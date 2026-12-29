# Rscript verification/external/check_82ab.R
# Require identical fitted rows, group labels, column order and binary
# inputs. Probe columns are checked separately from the fitting terms.
source("verification/core/compare.R")
source("82_spatial_matches/response_design.R")
replay <- "verification/external/iterations/82/inputs"
read_ref <- function(name) read_parquet(file.path(replay,paste0(name,".parquet")))
archived <- function(name) read_tsv(file.path(replay,paste0(name,".tsv")))
signature <- function(x,type="double") {
  if (is.matrix(x)) x <- as.vector(t(x))
  z <- if (type=="double") as.double(x) else as.integer(x)
  bytes <- writeBin(z,raw(),size=if (type=="double") 8L else 4L,endian="little")
  digest::digest(bytes,algo="sha256",serialize=FALSE)
}
rot <- read_rotations()
selections <- screen_calls()
tests <- list(rotations=compare_tables(rot,"../investigations/discordance/results/rotations.tsv","rotations"))
digest <- membership <- libraries <- list()
for (mask in supports) {
  inputs <- balance_inputs(mask)
  for (zone in main_bands) {
    y <- inputs$mark[[zone]]
    key <- paste(mask,zone,sep="_")
    if (mask %in% c("main","full")) tests[[key]] <- compare_tables(y,read_ref(key),key)
    hashes <- lapply(y[setdiff(names(y),"row")],signature)
    libraries[[key]] <- data.frame(mask,zone,rows=nrow(y),hashes,check.names=FALSE)
  }
  for (fold in 0:1) {
    fixed <- inputs$fixed[[fold+1L]]
    if (mask %in% c("main","full")) {
      key <- paste0(mask,"_fold",fold)
      tests[[key]] <- compare_tables(data.frame(fixed,row=inputs$row),read_ref(key),key)
    }
    for (i in seq_len(nrow(rot))) {
      exposure <- date_features(rot[i, ],inputs$mark,mask=="full")
      base <- cbind(fixed,exposure$controls)
      for (spec in specifications) {
        d <- selected_peaks(selections,inputs$row,spec,rot$split[i])
        if (fold==0) membership[[length(membership)+1L]] <- data.frame(mask,spec,rot=i-1L,rows=nrow(d),
            row_hash=signature(d$row,"integer"),group_hash=signature(match(d$group,responses)-1L,"integer"))
        models <- list(control=base)
        if (mask %in% c("main","distal")) models$other_response <- cbind(base,inputs$changes)
        p <- as.matrix(exposure$diagnostics[d$index, ])
        for (model in names(models)) {
          x <- as.matrix(models[[model]][d$index, ])
          digest[[length(digest)+1L]] <- data.frame(mask,spec,rot=i-1L,fold,model,n=nrow(x),
              columns=ncol(x),fortran=TRUE,terms=paste(colnames(x),collapse=" "),
              names=paste(colnames(p),collapse=" "),design=signature(x),probe=signature(p))
        }
      }
    }
  }
  cat(mask,length(digest),"matrix digests\n")
}
actual <- list(design=dplyr::bind_rows(digest),membership=dplyr::bind_rows(membership),
               libraries=dplyr::bind_rows(libraries))
for (name in names(actual)) {
  target <- archived(name)
  if ("fortran" %in% names(target)) target$fortran <- as.logical(target$fortran)
  tests[[name]] <- compare_tables(actual[[name]],target,name)
}
save_comparison(do.call(rbind,tests),"verification/external/82ab.tsv")
