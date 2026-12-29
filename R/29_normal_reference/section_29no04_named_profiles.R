# 29_normal_reference/section_29no04_named_profiles.R
# Do the named H3K27me1 measurements agree better with P12 or P94 cerebellum?
# Unit    one eligible gene named unambiguously in sheet 8C, measured in 20 libraries
# Inputs  29no03 worksheet assignments, 29c12 coding counts, 29c13 normal age coefficients
# Outputs 29_normal_reference/tables/ parmar_remeasured.tsv.gz, parmar_agreement.tsv, held genes and fold statistics
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no04_named_profiles.R

library(data.table)
setDTthreads(1L)
source("29_coding/gene_comparisons.R")
source("shared/decimal_input.R")
out <- "29_normal_reference/tables"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
worksheet <- fread(file.path(out,"parmar_8C.tsv.gz"),dec=".",na.strings="NA")
assigned <- fread(file.path(out,"workbook_assignment.tsv.gz"))
genes <- fread(file.path(coding_tables,"coding_genes.tsv.gz"))
measurements <- c("normal","me1","adult")
eligible <- genes[eligible==TRUE & ambiguous_symbol==FALSE,
                   .(id,name,chrom,gene_bp,retained_bp,intact)]
stopifnot(identical(worksheet$name,assigned$name),!anyDuplicated(eligible$name))

# 29no04.1  Keep the worksheet and coding measurements on their own scales ----
# Only 8C carries symbols. Use its two me1 and RNA measurements
# separately and as arithmetic means. Preserve the vM25 coding
# order when aligning the library profiles.
paper <- as.data.table(reparse_decimal(worksheet))
paper[,id:=assigned$id_vM25]
matched <- paper[!is.na(id)]
stopifnot(!anyDuplicated(matched$id))
d <- eligible[id %in% matched$id]
observed <- matched[match(d$id,id)]
stopifnot(identical(d$name,observed$name),nrow(d)==11992L)
d <- cbind(d,observed[,.(me1_1,me1_2,rna1,rna2)])
d[,published:=(me1_1+me1_2)/2]
d[,published_rna:=(rna1+rna2)/2]

# 29no04.2  Use the same retained length in every sample ----
# Count densities are fragments per kb per million mapped
# fragments. Adult me1 and adult me3 use Bap1 controls.
# Estimate the normal age effect from the full normal model,
# including genes missing a fitted value after count filtering.
coding_density <- function(label) {
  path <- file.path(coding_tables,paste0("coding_",label,"_"))
  libraries <- fread(paste0(path,"libraries.tsv"))
  counts <- fread(paste0(path,"counts.tsv.gz"))[scope=="coding" & mode=="map30"]
  selected <- counts[match(d$id,id)]
  conditions <- if (label=="normal") c("P12","P94") else c("ctrl","mut")
  n <- if (label=="normal") 2L else 4L
  stopifnot(!anyDuplicated(libraries$key),!anyDuplicated(counts$id),identical(d$id,selected$id),
      all(selected$bp==d$retained_bp),identical(libraries$condition,rep(conditions,each=n)),
      all(libraries$rep==rep(seq_len(n),2L)))
  y <- as.matrix(selected[,libraries$key,with=FALSE])
  cpm <- sweep(1e6*y,2L,libraries$map30,"/")
  list(meta=libraries,value=1000*cpm/d$retained_bp)
}
profiles <- setNames(lapply(measurements,coding_density),measurements)
for (label in measurements) {
  p <- profiles[[label]]
  if (label=="normal") {
    d[,P12:=rowMeans(p$value[,1:2])]
    d[,P94:=rowMeans(p$value[,3:4])]
  } else {
    d[,(paste0(label,"_ctl")):=Reduce("+",lapply(1:4,function(i)p$value[,i]))/4]
  }
  d <- cbind(d,as.data.table(p$value))
}
model <- fread(file.path(coding_tables,"coding_normal_models.tsv.gz"),dec=".")[model==primary_model]
stopifnot(!anyDuplicated(model$id),!anyDuplicated(names(d)))
d[,age_estimate:=model$logFC[match(id,model$id)]]
d[,age_q:=model$q[match(id,model$id)]]
print(d[name %in% c("Mctp1","Rims1","Syt1","Zbtb20","Lsamp","Drosha"),
         .(name,published,published_rna,P12,P94,me1_ctl,adult_ctl,age_estimate,age_q)])
cat(sum(is.na(d$age_estimate)),"matched genes have no age estimate\n")
write_precise(d,file.path(out,"parmar_remeasured.tsv.gz"))

# 29no04.3  Reserve one chromosome at a time ----
# First predict the P94 mean from the published mean. Training
# chromosomes determine both slope and intercept. Compare with
# the held chromosome's prediction from the training mean.
example <- gene_association(d$published,d$P94,d$chrom)
print(example$summary)
held <- cbind(d[,.(name,id,chrom,published,P94)],predicted=example$prediction,
                training_mean=example$baseline)
write_precise(held,file.path(out,"published_to_P94.tsv.gz"))

# 29no04.4  Distinguish whole, partially retained and long genes ----
# Re-rank the retained genes after each chromosome omission for
# the Spearman interval. Long means at least 100 kb in vM25.
# The 'whole' comparison admits only fully retained genes.
groups <- list(overall=rep(TRUE,nrow(d)),whole=d$intact,long=d$gene_bp>=100000L)
first <- c("published","me1_1","me1_2","P12","P94","me1_ctl","published_rna")
second <- c("me1_1","me1_2","published_rna","me1_ctl","adult_ctl","P12","P94",profiles$normal$meta$key)
pairs <- CJ(pop=names(groups),first=first,second=second,sorted=FALSE)[first!=second]
one_association <- function(i) {
  key <- pairs[i]
  x <- d[[key$first]]
  y <- d[[key$second]]
  use <- groups[[key$pop]] & is.finite(x) & is.finite(y)
  result <- gene_association(x[use],y[use],d$chrom[use])
  list(estimate=cbind(key,result$summary),folds=cbind(key,result$folds))
}
results <- parallel::mclapply(seq_len(nrow(pairs)),one_association,mc.cores=workers)
if (any(vapply(results,inherits,TRUE,"try-error"))) stop("Inspect association fits")
agreement <- rbindlist(lapply(results,"[[","estimate"))
folds <- rbindlist(lapply(results,"[[","folds"))
print(agreement[pop=="overall" & first=="published",.(second,n,pearson,rho,rho_low,rho_high,R2cv)])
write_precise(agreement,file.path(out,"parmar_agreement.tsv"))
write_precise(folds,file.path(out,"parmar_omissions.tsv.gz"))
cat("Saved",nrow(agreement),"associations and",nrow(folds),"omissions in",out,"\n")
