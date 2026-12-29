# 29_me1_prediction/section_29mp02_feature_matrices.R
# Which initial levels and changes enter gene and within-gene prediction?
# Unit    one coding gene with separate baseline, response, count and fitted columns
# Inputs  29mp01 gene features, 29c12–15 counts, edgeR models and block features, plus the ub extension
# Outputs 29_me1_prediction/tables/ me1_gene initial and extended features and block coverage checks
# From research/R in mariner_env run
# Rscript 29_me1_prediction/section_29mp02_feature_matrices.R

library(data.table)
setDTthreads(1L)
source("29_me1_prediction/assay_inputs.R")
out <- prediction_root
genes <- fread(file.path(study_tables,"coding_methyl_forms.tsv.gz"),dec=".")
# Reproduce the historical decimal handoff for the overlap
# fraction. Test the 80% decision before and after decoding.
decoded <- reparse_decimal(genes[,.(min_overlap)])$min_overlap
stopifnot(identical(genes$min_overlap>=.80,decoded>=.80))
genes[,min_overlap:=decoded]
basis <- fread(file.path(out,"me1_predictor_basis.tsv.gz"),dec=".")
samples <- fread("29_k36/tables/k36_metadata.tsv")[mark=="H3K36me2"][order(condition,rep)]
tracks <- samples$track
stopifnot(identical(genes$id,basis$id),all(genes$retained_bp==basis$retained_bp),
        identical(samples$sex,rep(rep(c("M","F"),each=3L),2L)))

# 29mp02.1  Calculate K36 change under four sample definitions ----
# Use the mean of log plotting intensities across preparations,
# with all six sample pairs by default. The sex-specific and
# pair-4 exclusion models use their own corresponding controls.
d <- cbind(genes,basis[,!c("id","retained_bp")])
d[,ln_bp:=log(gene_bp)]
d[,ln_clean:=log(retained_bp)]
y <- historical_log(1+as.matrix(d[,..tracks]))
panels <- list(all=1:6,males=1:3,females=4:6,drop4=c(1:3,5:6))
for (group in names(panels)) {
  ids <- panels[[group]]
  suffix <- if (group=="all") "" else paste0("_",group)
  d[,(paste0(c("k36_ctrl","k36_effect"),suffix)):=
        list(rowMeans(y[,ids]),rowMeans(y[,ids+6L]-y[,ids]))]
}
print(d[1:3,.(id,name,retained_bp,k36_effect,k36_effect_drop4)])

# 29mp02.2  Separate log-count comparisons from fitted edgeR changes ----
# Genes without a fitted effect still yield finite log-count
# responses. Distinguish reintroducing those genes from changing
# the predictors in a fixed cohort.
measurements <- list()
for (mark in c(initial_marks,"ub","normal")) {
  values <- count_profiles(d,mark)
  if (mark %in% c("early","adult","me1")) for (tag in names(halves))
    stopifnot(max(abs(values[[paste0(mark,"_effect_",tag)]]-d[[paste0(mark,"_delta_",tag)]]))<1e-8)
  fitted <- values[[paste0(mark,"_fit")]]
  cat(mark,sum(is.finite(fitted)),"fitted and",sum(!is.finite(fitted)),"without a fitted response\n")
  measurements[[mark]] <- values
}
for (phase in phases) {
  columns <- c(initial_marks,versions[[phase]])
  inputs <- cbind(d,do.call(cbind,unname(measurements[columns])))
  stopifnot(!anyDuplicated(names(inputs)))
  write_precise(inputs,file.path(out,paste0("me1_gene_",phase,"_features.tsv.gz")))
}

# 29mp02.3  Bound every block total by the corresponding gene total ----
# Only full 25 kb blocks were eligible. A retained terminal
# fragment can therefore contribute to a gene but no block.
long <- d[gene_bp>=100000L]
blocks <- block_features("all")
index <- match(blocks$id,long$id)
stopifnot(!anyNA(index),setequal(blocks$id,long$id),all(blocks$expressed==long$expressed[index]))
fields <- c("GC","CG","hidden","unresolved",tracks)
area <- rowsum(as.matrix(blocks[,..fields])*blocks$bp,index)
whole <- as.matrix(long[,..fields])*long$retained_bp
bad <- which(area>whole+1e-5+abs(whole)*1e-6,arr.ind=TRUE)
if (nrow(bad)) stop("Block area exceeds gene at ",long$id[bad[1L,1L]]," ",fields[bad[1L,2L]])
check <- data.table(id=long$id,retained=long$retained_bp,block_bp=rowsum(blocks$bp,index)[,1L],
         n=tabulate(index),largest_excess=apply(area-whole,1L,max))
print(check[,.(genes=.N,blocks=sum(n),covered=sum(retained==block_bp),largest=max(largest_excess))])
write_precise(check,file.path(out,"block_gene_agreement.tsv"))
cat("Saved all",length(phases),"assay combinations in",out,"\n")
