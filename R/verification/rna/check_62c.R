# From research/R in mariner_env   Rscript verification/rna/check_62c.R
source("verification/rna/mixture_tables.R")
files <- c("selected.tsv","profiles.tsv","pools.tsv","fold_bounds.tsv","allowed_variation.tsv")
checks <- lapply(files,check62)
for (name in c("pools","profiles")) {
  checks[[name]] <- compare_sheet(read62(paste0(name,"_model.tsv")),read62(paste0(name,".tsv"),reference62),
                                  paste(name,"model boundary"),atol=0,rtol=0)
}
prior <- read62("mature_observed.tsv.gz",prior62)
prior <- subset(prior,half=="all" & unit=="windows" & design=="separate" & restriction=="all" &
                  profile %in% c("all_lab","shared7","shared12"))
id <- paste(prior$profile,prior$split,ifelse(prior$arm=="H3K4me3_RING1B","A","B"))
stopifnot(length(id)==24L,!anyDuplicated(id))
compare <- function(table,label,values) {
  j <- match(paste(table$spec,table$screen,table$arm),id)
  expected <- as.matrix(prior[unique(label)])
  ref <- expected[cbind(j,match(label,colnames(expected)))]
  data.frame(table[c("spec","screen","arm")],field=label,observed=values,reference=ref,
             difference=values-ref)
}
profiles <- read62("profiles.tsv")
observed <- read62("pools.tsv")
review <- rbind(compare(profiles,profiles$cell,profiles$mean),
  compare(observed,paste(ifelse(observed$age=="adult","adult","young"),
                         toupper(substr(observed$sex,1,1)),sep="_"),observed$change))
stopifnot(nrow(review)==248L,max(abs(review$difference))<1e-5)
print(review[which.max(abs(review$difference)),])
write.table(review,"verification/rna/62c_predecessor.tsv",sep="\t",row.names=FALSE,quote=FALSE)
write_checks(do.call(rbind,checks),"verification/rna/62c.tsv")
