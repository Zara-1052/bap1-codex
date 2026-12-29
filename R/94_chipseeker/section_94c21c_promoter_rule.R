# 94_chipseeker/section_94c21c_promoter_rule.R
# Can a default window explain unsplit Promoter annotations?
# Unit    A promoter call at a known signed distance from a transcript start.
# Inputs  Installed ChIPseeker 1.42.1, 94c05 summit returns at 1 kb and 3 kb.
# Outputs 94_chipseeker/tables/{promoter_method.tsv,promoter_labels.tsv}.
# From research/R in mariner_env with astra-R run
# Rscript 94_chipseeker/section_94c21c_promoter_rule.R

source("94_chipseeker/annotation_files.R")
source("94_chipseeker/categories.R")
package <- "ChIPseeker"
version <- as.character(packageVersion(package))

# 1. Inspect the installed implementation at the exact version used
# for these comparisons. It is not evidence of the historical lab version.
options <- formals(getFromNamespace("annotatePeak",package))
priority <- eval(options$genomicAnnotationPriority)
default <- eval(options$tssRegion)
code <- deparse(getFromNamespace("getGenomicAnnotation",package))
rule <- paste(trimws(code),collapse=" ")
inclusive <- grepl("distance >= tssRegion[1] & distance <= tssRegion[2]",rule,fixed=TRUE)
split <- grepl("if (pm/1000 >= 2)",rule,fixed=TRUE)
method <- data.frame(package,version,default_start=default[1],default_end=default[2],
    first=priority[1],priority=paste(priority,collapse=" > "),inclusive,split_from_2kb=split)
print(method)
if (!inclusive || !split || priority[1]!="Promoter") stop("Inspect the package implementation")
write_precise(method,file.path(table_dir,"promoter_method.tsv"))

# 2. Rebuild the expected promoter name from the distance only. A
# 1-kb window is unsplit. For 3 kb the first band includes both ±1000
# and each further band includes its outer boundary.
promoter_name <- function(distance,window) {
  d <- abs(distance)
  expected <- rep(NA_character_,length(d))
  expected[d<=window] <- "Promoter"
  if (window>=2000) {
    expected[d<=1000] <- "Promoter (<=1kb)"
    expected[d>1000 & d<=2000] <- "Promoter (1-2kb)"
    expected[d>2000 & d<=3000] <- "Promoter (2-3kb)"
  }
  expected
}
groups <- list()
for (label in later) for (window in windows) {
  x <- readRDS(labeled_path(paste0("B_",label,"_lab_summit"),window))
  expected <- promoter_name(x$distanceToTSS,window)
  actual <- ifelse(startsWith(x$annotation,"Promoter"),x$annotation,NA_character_)
  wrong <- is.na(expected)!=is.na(actual) | (!is.na(expected) & !is.na(actual) & actual!=expected)
  if (any(wrong)) {
    print(head(x[wrong,c("row","distanceToTSS","annotation")]))
    stop("Unexpected promoter labels in ",label)
  }
  for (name in unique(actual[!is.na(actual)])) {
    distances <- x$distanceToTSS[which(actual==name)]
    groups[[paste(label,window,name)]] <- data.frame(label,window,name,
       n=length(distances),min_abs=min(abs(distances)),max_abs=max(abs(distances)),
       on_boundary=sum(abs(distances)%%1000==0 & distances!=0))
  }
}
bands <- do.call(rbind,groups)
print(bands,row.names=FALSE)
write_precise(bands,file.path(table_dir,"promoter_labels.tsv"))
cat("Saved",nrow(bands),"empirical promoter bands and the installed defaults in",table_dir,"\n")
