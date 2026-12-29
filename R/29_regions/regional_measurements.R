# 29_regions/regional_measurements.R
# Match one set of requested summits to the shared tile matrices.
source("29_regions/tile_sources.R")
region_index <- function() fread(file.path(regional_root,"regional_grid.tsv.gz"))
other_marks <- c(H3K27ac="ac",H3K9me3="k9",H3K36me2="k36",H3K36me3="k36tri")
age_pairs <- list(c("P7","P21"),c("P12","P21"),c("P7","P12"))
reference_vector <- function(d,columns=public_signals) {
  centers <- fread(file.path(regional_root,"regional_reference.tsv"))
  # Recover the original shortest decimal text before parsing it
  # with the same reader as the independent regional analyses.
  centers <- as.data.table(reparse_decimal(centers))
  table <- dcast(centers,chrom~gsm,value.var="median")
  value <- as.matrix(table[match(d$chrom,chrom),columns,with=FALSE])
  stopifnot(all(is.finite(value)),min(value)>0)
  value
}
region_data <- function(d,columns,zones=ranges$region) {
  all <- region_index()
  index <- match(d$landmark,all$landmark)
  if (anyNA(index)) stop("Missing regional key ",d$landmark[which(is.na(index))[1L]])
  stopifnot(!anyDuplicated(index),identical(d$chrom,all$chrom[index]),all(d$center==all$center[index]),
     !anyDuplicated(columns),all(zones %in% ranges$region))
  fields <- c("row","range","side","tiles","valid",columns)
  selected <- rbindlist(lapply(unique(d$chrom),function(chr) {
    x <- readRDS(file.path(regional_root,"grid",paste0(chr,".rds")))
    x[range %in% zones & row %in% (index-1L),..fields]
  }))
  results <- list()
  for (zone in zones) {
    parts <- list()
    for (label in sides_for(zone)) {
      y <- selected[range==zone & side==label]
      order <- match(index-1L,y$row)
      stopifnot(!anyDuplicated(y$row),!anyNA(order))
      y <- y[order]
      v <- as.matrix(y[,..columns])
      stopifnot(all(is.finite(v)))
      parts[[label]] <- list(valid=y$valid,tiles=y$tiles,value=v)
    }
    results[[zone]] <- parts
  }
  results
}
# A region is complete only when both of its sides meet their own
# support requirement. Pool measurements by available tile counts,
# not by averaging means from differently sized sets of tiles.
pool_tiles <- function(data,region,side="both") {
  signal <- data[[region]]
  if (side %in% names(signal)) return(signal[[side]])
  if (side!="both" || is.null(signal$left) || is.null(signal$right)) stop("Invalid side for ",region)
  l <- signal$left
  r <- signal$right
  n <- l$tiles+r$tiles
  list(valid=l$valid & r$valid,tiles=n,value=(l$value*l$tiles+r$value*r$tiles)/pmax(n,1L))
}
relative_chip <- function(panel,medians) {
  v <- panel$value[,colnames(medians),drop=FALSE]
  np <- reticulate::import("numpy",convert=FALSE)
  y <- array_from_file(np$log2(np$array(v/medians+.1)))
  colnames(y) <- colnames(medians)
  y[!panel$valid,] <- NA_real_
  y
}
# IPs one and two share a single input. Average this pair before
# combining it with the remaining independent input units.
input_units <- function(value,age,scale) {
  key <- public_pairs[mark=="H3K27me3" & stage==age]
  stopifnot(key$input_gsm[1]==key$input_gsm[2],!anyDuplicated(key$input_gsm[-1L]),
            identical(as.integer(key$rep),seq_len(nrow(key))))
  ip <- value[,key$ip,drop=FALSE]
  reference <- value[,key$input_gsm,drop=FALSE]
  signal <- switch(scale,corrected=ip-reference,IP=ip,input=reference,stop("Unknown scale ",scale))
  cbind((signal[,1L]+signal[,2L])/2,signal[,-c(1L,2L),drop=FALSE])
}
public_signals_by_age <- function(panel,medians) {
  values <- relative_chip(panel,medians)
  result <- list()
  labels <- unique(public_pairs[,.(mark,stage)])[order(mark,stage)]
  for (i in seq_len(nrow(labels))) {
    antibody <- labels$mark[i]
    age <- labels$stage[i]
    if (antibody=="H3K27me3") {
      for (scale in c("corrected","IP","input")) {
        v <- input_units(values,age,scale)
        half <- if (ncol(v)==4L) 1:2 else 1L
        key <- if (scale=="corrected") age else paste(age,scale,sep="_")
        result[[key]] <- ordered_mean(v)
        result[[paste0(key,"_A")]] <- ordered_mean(v[,half,drop=FALSE])
        result[[paste0(key,"_B")]] <- ordered_mean(v[,-half,drop=FALSE])
      }
    } else {
      selected <- public_pairs[mark==antibody & stage==age]
      stopifnot(nrow(selected)==1L)
      key <- paste(age,other_marks[[antibody]],sep="_")
      result[[key]] <- values[,selected$ip]-values[,selected$input_gsm]
    }
  }
  for (comparison in age_pairs) {
    early <- comparison[1L]
    late <- comparison[2L]
    for (field in names(result)[startsWith(names(result),early)]) {
      later <- sub(early,late,field,fixed=TRUE)
      name <- sub(early,paste0(late,"m",early),field,fixed=TRUE)
      if (later %in% names(result)) result[[name]] <- result[[later]]-result[[field]]
    }
  }
  as.data.table(result)
}
lab_signals_by_age <- function(panel) {
  result <- list()
  for (age in names(lab_marks)) for (mark in lab_marks[[age]]) {
    key <- if (age=="P12") paste0("e_",mark) else mark
    y <- panel$value[,lab_columns(age,mark),drop=FALSE]
    y[!panel$valid,] <- NA_real_
    z <- signal_log(y)
    n <- ncol(z)%/%2L
    control <- z[,seq_len(n),drop=FALSE]
    mutant <- z[,n+seq_len(n),drop=FALSE]
    result[[paste0(key,"_c")]] <- ordered_mean(control)
    result[[paste0(key,"_m")]] <- ordered_mean(mutant)
    result[[paste0(key,"_d")]] <- ordered_mean(mutant-control)
    if (mark=="me3") {
      result[[paste0(key,"_c_A")]] <- ordered_mean(control[,1:2])
      result[[paste0(key,"_d_A")]] <- ordered_mean((mutant-control)[,1:2])
      result[[paste0(key,"_c_B")]] <- ordered_mean(control[,3:4])
      result[[paste0(key,"_d_B")]] <- ordered_mean((mutant-control)[,3:4])
    }
  }
  as.data.table(result)
}

# Combine only the regions and columns requested by the analysis.
# Read the original d fields first to avoid changing their precision.
regional_sites <- function(population="primary",zones=ranges$region,fields=NULL) {
  if (population=="primary") d <- joint_sites() else {
    full <- landmark_set("ub","local","all")
    d <- switch(population,gain=full[direction=="gain" & !epi_me3],
         other=full[epi_ac & direction!="gain" & !epi_me3],
         public=full[direction=="gain" & ext_ac_P60==2L & !epi_me3],
         stop("Unknown population ",population))
  }
  key <- region_index()
  i <- match(d$landmark,key$landmark)
  stopifnot(!anyNA(i),all(d$chrom==key$chrom[i]),all(d$center==key$center[i]))
  d[,tile:=key$tile[i]]
  for (zone in zones) {
    values <- readRDS(file.path(regional_root,"derived",paste0(zone,".rds")))
    selected <- setdiff(names(values),names(d))
    if (!is.null(fields)) selected <- intersect(selected,fields)
    if (length(selected)) d <- cbind(d,values[i,selected,with=FALSE])
  }
  if (!is.null(fields) && any(!fields %in% names(d))) stop("Missing field ",setdiff(fields,names(d))[1L])
  d
}
