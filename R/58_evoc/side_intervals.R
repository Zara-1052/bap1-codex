# 58_evoc/side_intervals.R
# Pool intervals collapse repeated uses of the same experimental pair.
# The chromosome interval instead omits one genomic block from each
# assignment before averaging. Some small subsets lack a valid fit.
group_differences <- list(c("gain_KR","gain_Aclow"),c("gain","loss"),c("gain","stable"),
              c("gain_KR","gain_neither_noac"),c("gain_Aclow","gain_neither_noac"))
# A record has a one-row grouping key, one row of labels per endpoint,
# and a matrix of estimates [full + 19 omissions, endpoint].
side_record <- function(key,tags,values) {
  if (length(dim(values))==3L) {
    labels <- dimnames(values)[[3]]
    stopifnot(length(labels)==dim(values)[3])
    tags <- do.call(rbind,lapply(labels,function(label) data.frame(tags,side=label)))
    dim(values) <- c(20L,nrow(tags))
  }
  stopifnot(nrow(key)==1L,nrow(values)==20L,ncol(values)==nrow(tags),all(is.finite(values)))
  list(key=key,tags=tags,values=values)
}
# Compare like rules only, and keep a result only if all eight screens
# are represented. Record the ones that fail this check at the caller.
contrasts_by_screen <- function(fits) {
  original <- names(fits)
  for (pair in group_differences) {
    for (name in original[startsWith(original,paste0(pair[1]," "))]) {
      second <- sub(paste0("^",pair[1]," "),paste0(pair[2]," "),name)
      if (!second %in% original) next
      a <- fits[[name]]
      b <- fits[[second]]
      stopifnot(identical(a$tags,b$tags))
      a$key$group <- paste(pair,collapse="_minus_")
      a$values <- a$values-b$values
      fits[[sub(paste0("^",pair[1]," "),paste0(a$key$group," "),name)]] <- a
    }
  }
  fits
}
side_intervals <- function(records,jobs) {
  by_screen <- lapply(records,contrasts_by_screen)
  eligible <- Reduce(intersect,lapply(by_screen,names))
  stopifnot(length(jobs)==8L,identical(names(by_screen),names(jobs)))
  ids <- lapply(c("early","adult"),function(age)
    vapply(jobs,function(job) paste0(job$sex,3L-job[[age]]),""))
  combined <- lapply(eligible,function(label) {
    parts <- lapply(by_screen,"[[",label)
    first <- parts[[1]]
    stopifnot(all(vapply(parts,function(z) identical(first$tags,z$tags),TRUE)))
    values <- lapply(parts,"[[","values")
    average <- Reduce("+",values)/8
    points <- do.call(rbind,lapply(values,function(d) d[1, ,drop=FALSE]))
    fixed <- average[1, ]
    omit <- average[-1, ,drop=FALSE]
    half <- qt(.975,18)*sqrt(18/19*colSums(sweep(omit,2,colMeans(omit))^2))
    summary <- data.frame(first$key,first$tags,value=fixed,lo=fixed-half,hi=fixed+half,
            minimum=apply(points,2,min),maximum=apply(points,2,max),row.names=NULL)
    for (age in 1:2) {
      i <- which(startsWith(first$tags$effect,c("P12","adult")[age]))
      if (!length(i)) next
      pair <- rowsum(points[,i,drop=FALSE],ids[[age]])/2
      stopifnot(all(table(ids[[age]])==2L),max(abs(colMeans(pair)-fixed[i]))<1e-8)
      hw <- qt(.975,3)*apply(pair,2,sd)/2
      for (name in c("F2","M2","F1","M1")) summary[i,name] <- pair[name, ]
      summary[i,"pool_lo"] <- fixed[i]-hw
      summary[i,"pool_hi"] <- fixed[i]+hw
    }
    summary
  })
  dplyr::bind_rows(combined)
}
