# From research/R   Rscript verification/rna/check_62q_impact.R
source("verification/rna/mixture_tables.R")
first <- "verification/rna/62q_supplied"
baseline <- read62("matched_weights.rds",first)
fresh <- read62("matched_weights.rds")
key <- setdiff(names(fresh),"weight")
stopifnot(all(fresh[key]==baseline[key]))
affected <- fresh$weight!=baseline$weight
changed <- data.frame(fresh[affected,],prior=baseline$weight[affected],
                      difference=fresh$weight[affected]-baseline$weight[affected])
write_precise(changed,"verification/rna/62q_weight_changes.tsv")
print(aggregate(abs(difference)~mode,changed,max))
counts <- list()
for (file in c("matched_reference_levels.tsv","matched_reference_screens.tsv","matched_reference.tsv")) {
  x <- read62(file)
  y <- read62(file,first)
  z <- read62(file,"../reviews/integrated")
  stopifnot(identical(names(x),names(y)),nrow(x)==nrow(y),nrow(y)==nrow(z))
  for (field in names(x)) {
    stopifnot(all(is.na(x[[field]])==is.na(y[[field]])))
    if (!is.numeric(x[[field]])) {
      stopifnot(identical(x[[field]],y[[field]]))
      next
    }
    delta <- abs(x[[field]]-y[[field]])
    old <- abs(x[[field]]-z[[field]])
    outside <- old>1e-12+5.01e-11*abs(z[[field]])
    largest <- which.max(delta)
    sign_changes <- sum(sign(x[[field]])!=sign(y[[field]]),na.rm=TRUE)
    counts[[length(counts)+1L]] <- data.frame(file=file,field=field,n=sum(!is.na(delta)),
      changed=sum(delta>0,na.rm=TRUE),max_abs=max(delta,na.rm=TRUE),
      largest_row=largest,sign_changes=sign_changes,outside=sum(outside,na.rm=TRUE))
    if (any(outside,na.rm=TRUE)) {
      i <- which(outside)
      rows <- data.frame(row=i,x[i,1:8],field=field,current=x[[field]][i],same_sites=y[[field]][i],
                         archive=z[[field]][i],difference=x[[field]][i]-z[[field]][i])
      write_precise(rows,paste0("verification/rna/62q_",field,"_differences.tsv"))
    }
  }
}
report <- do.call(rbind,counts)
write_precise(report,"verification/rna/62q_impact.tsv")
print(aggregate(cbind(outside,sign_changes)~file,report,sum))
cat("Largest weighted numerical displacement",max(report$max_abs),"\n")
