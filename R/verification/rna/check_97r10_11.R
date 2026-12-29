# verification/rna/check_97r10_11.R
# Rscript verification/rna/check_97r10_11.R from research/R in mariner_env
# All selected gene IDs and counts must match. The original pair products
# had 12 significant digits. Use 5.01e-12 relative plus 1e-12 absolute.
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
old <- "../reviews/final/rna"
fresh <- "10_rna/requantified"
input <- "97_rna_discussion/tables"
tables <- read.delim(file.path(input,"rna_counts.tsv"))
scores <- read.delim(file.path(input,"rna_summary.tsv"))
sets <- readRDS(file.path(input,"rna_sets.rds"))
family <- read.delim(file.path(input,"rna_genes.tsv.gz"))
libraries <- read.delim(file.path(input,"rna_groups.tsv"))
age <- read.delim(file.path(input,"rna_recurring.tsv"))
pairs <- read.delim(file.path(input,"rna_pair_products.tsv"))
test <- read.delim(file.path(input,"rna_interactions.tsv"))
ids <- unique(libraries$id)
stopifnot(length(ids)==23L,all(table(libraries$accession[libraries$id!="early" & libraries$id!="adult"])==15L))
for (id in ids[startsWith(ids,"adult_")]) {
  x <- libraries[libraries$id==id,]
  stopifnot(all(table(x$pair,x$condition)==1L),nrow(x)==10L,
            paste0(sort(unique(x$pair)),collapse="")==sub("adult_","",id))
}
key <- function(d,fields) do.call(paste,c(d[fields],sep=" "))
index <- function(a,b,fields) {
  ka <- key(a,fields)
  kb <- key(b,fields)
  stopifnot(!anyDuplicated(ka),!anyDuplicated(kb),setequal(ka,kb))
  match(ka,kb)
}
records <- membership <- list()
for (run in c("retained","fresh")) {
  equal <- if (run=="retained") old else file.path(fresh,"equal_samples")
  report <- if (run=="retained") old else file.path(fresh,"age")
  gene_tables <- if (run=="retained") file.path(work,"scratch/review_rna") else file.path(equal,"fits")
  x <- tables[tables$route==run,]
  ref <- subset(read.delim(file.path(equal,"equal_n.tsv")),model=="adjusted")
  j <- index(x,ref,c("id","scope","criterion"))
  fields <- c("n","up","down","valid_q","denominator","per_group")
  stopifnot(all(x[fields]==ref[j,fields]))
  reference <- subset(read.delim(file.path(report,"call_summary.tsv")),model=="adjusted")
  names(reference)[match(c("family","cut","adult_bigger","smaller"),names(reference))] <-
    c("scope","criterion","higher","lower")
  typed <- scores[scores$route==run,]
  j <- index(typed,reference,c("scope","criterion"))
  fields <- setdiff(names(typed),"route")
  stopifnot(all(typed[fields]==reference[j,fields]))
  common <- read.delim(file.path(equal,"common_counts.tsv"))$gene_id
  stopifnot(identical(common,family$gene_id[family$route==run & family$eligible]))
  for (id in ids) {
    fit <- read.delim(file.path(gene_tables,paste0(id,"_adjusted.tsv.gz")))
    for (scope in c("standard","common")) {
      z <- fit
      if (scope=="common") {
        z <- fit[match(common,fit$gene_id),]
        z$gene_id <- common
        z$q <- p.adjust(ifelse(is.na(z$p),1,z$p),"BH")
        z$bounded_q <- p.adjust(ifelse(is.na(z$bounded_p),1,z$bounded_p),"BH")
      }
      target <- list(q_only=which(z$q<.05),q_and_1.5_fold=which(z$q<.05 & abs(z$logFC)>log2(1.5)),
                     test_1.5_fold=which(z$bounded_q<.05))
      nameset <- sets[[paste(run,id,scope)]]
      for (test_name in names(target)) {
        selected <- z$gene_id[target[[test_name]]]
        if (!identical(selected,nameset[[test_name]])) stop(run," ",id," ",scope," ",test_name)
        membership[[length(membership)+1L]] <- data.frame(run,id,scope,criterion=test_name,
                    source=if (run=="retained") "archived gene fits" else "10f fresh Salmon fits",
                    measured=nrow(z),selected=length(selected),all_ids_exact=TRUE)
      }
    }
  }
}
# Original and freshly quantified counts can differ even for equal medians.
changes <- read.delim(file.path(input,"rna_changes.tsv"))
stopifnot(all(changes$fresh-changes$retained==changes$entering-changes$leaving))
write_precise(do.call(rbind,membership),"verification/rna/97r10.tsv")
products <- read.delim(file.path(old,"cross_products.tsv"))
subset <- products[products$panel=="genes50" & products$scale=="raw" &
             products$source %in% c("DESeq","workbook") & products$metric %in% age$metric,]
j <- index(age,subset,c("source","metric","n"))
fields <- c("mean","genome_lo","genome_hi")
a <- as.matrix(age[fields])
b <- as.matrix(subset[j,fields])
delta <- abs(a-b)
stopifnot(all(delta<1e-12+5.01e-12*abs(b)),all(sign(a)==sign(b)))
all_pairs <- read.delim(file.path(old,"cross_strata.tsv"))
ref <- all_pairs[all_pairs$scale=="raw" & as.logical(all_pairs$same_stage) &
                 all_pairs$source %in% c("DESeq","workbook"),]
j <- index(pairs,ref,c("source","n","left","right"))
difference <- abs(pairs$product-ref$product[j])
stopifnot(all(difference<1e-12+5.01e-12*abs(ref$product[j])))
ref <- read.delim(file.path(old,"interactions.tsv"))
chosen <- ref[ref$model=="adjusted" & ref$scope=="all",]
stopifnot(all(unlist(test)==unlist(chosen[3:8])))
result <- data.frame(test=c("recurring effects and limits","distinct pairs","age interactions"),
      cells=c(length(delta),length(difference),ncol(test)),maximum=c(max(delta),max(difference),0),
      affected=c(sum(delta!=0),sum(difference!=0),0))
print(result)
write_precise(result,"verification/rna/97r11.tsv")
