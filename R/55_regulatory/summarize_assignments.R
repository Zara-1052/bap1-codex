# 55_regulatory/summarize_assignments.R
# Average eight assignments, preserving the common chromosome omission
# and the identity of the four actual pools at each age.
source("45_acquisition/genomic_intervals.R")
average_assignments <- function(keys,values,fields,pool_endpoints=character()) {
  stopifnot(nrow(keys)==length(values))
  partition <- do.call(paste,keys[fields])
  groups <- split(seq_len(nrow(keys)),factor(partition,levels=unique(partition)))
  summaries <- lapply(groups,function(i) {
    if (length(i)!=8) return(NULL)
    id <- keys[i, ]
    stopifnot(!anyDuplicated(id[c("early","adult","test_sex")]))
    parts <- values[i]
    stopifnot(all(vapply(parts,function(x) identical(colnames(x),colnames(parts[[1]])),TRUE)))
    mean_estimate <- Reduce("+",parts)/length(i)
    point <- do.call(rbind,lapply(parts,function(x) x[1, ,drop=FALSE]))
    result <- genomic_interval(mean_estimate)
    names(result)[1] <- "endpoint"
    result$smallest <- apply(point,2,min)
    result$largest <- apply(point,2,max)
    # A genotype outcome contains one early or adult pair. Each pair
    # occurs twice with a different choice at the opposite age. Interactions
    # and age changes have no single age-specific pool interval.
    if (length(pool_endpoints)) {
      for (age in c("P12","adult")) {
        columns <- which(result$endpoint %in% pool_endpoints & grepl(age,result$endpoint))
        if (!length(columns)) next
        batch <- if (age=="P12") 3L-id$early else 3L-id$adult
        pair <- paste0(id$test_sex,batch)
        stopifnot(length(unique(pair))==4,all(table(pair)==2))
        pair_means <- rowsum(point[,columns,drop=FALSE],pair,reorder=FALSE)/2
        stopifnot(max(abs(colMeans(pair_means)-result$value[columns]))<1e-8)
        half <- qt(.975,3)*apply(pair_means,2,sd)/sqrt(4)
        for (key in rownames(pair_means)) result[columns,key] <- pair_means[key, ]
        result[columns,"pool_lo"] <- result$value[columns]-half
        result[columns,"pool_hi"] <- result$value[columns]+half
      }
    }
    data.frame(id[1,fields,drop=FALSE],result,row.names=NULL)
  })
  dplyr::bind_rows(summaries)
}
