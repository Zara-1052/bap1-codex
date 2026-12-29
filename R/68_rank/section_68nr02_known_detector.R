# 68_rank/section_68nr02_known_detector.R
# Is the rank diagnostic zero for a simulated three-dimensional signal?
# Unit: one affine detector and six group means for an artificial word.
# Inputs: 2,500 random maps from the original normal generator.
# Outputs: tables/known_maps.tsv and example_matrix.tsv.
# Working directory: research/R
# Rscript 68_rank/section_68nr02_known_detector.R

source("68_rank/affine_restriction.R")
seed <- 552470L
n <- 2500L
generator <- reticulate::import("numpy",convert=FALSE)$random$default_rng(seed)
normal <- function(...) reticulate::py_to_r(generator$normal(size=list(...)))

# 1. Each word can have a different linear map and offset. Every
# observed vector is four-dimensional even though the input has
# only three varying components.
map <- normal(n,3L,4L)
offset <- normal(n,1L,4L)
latent <- normal(n,6L,3L)
measures <- array(0,c(n,6L,4L))
for (i in seq_len(n)) measures[i,,] <- sweep(latent[i,,]%*%map[i,,],2,offset[i,,],"+")
a <- measures[,2,]-measures[,1,]
b <- measures[,3,]-measures[,1,]
c <- measures[,4,]-measures[,1,]
gap <- measures[,5,]-measures[,6,]
cof <- reference_minors(a,b,c)
original <- rowSums(cof*gap)
stopifnot(max(abs(original))<1e-9)

# 2. Add a known fourth-axis difference. Check both the expected
# response and the full determinant without expanding along the last row.
truth <- as.vector(normal(n))
gap[,4] <- gap[,4]+truth
answer <- rowSums(cof*gap)
direct <- vapply(seq_len(n),function(i) det(rbind(a[i,],b[i,],c[i,],gap[i,])),0)
diagnostics <- data.frame(word=seq_len(n),original,truth,minor=cof[,4],answer,direct,
            known_error=answer-truth*cof[,4],direct_error=answer-direct)
stopifnot(max(abs(diagnostics$known_error))<1e-9,max(abs(diagnostics$direct_error))<1e-9)
example <- rbind(a[1,],b[1,],c[1,],gap[1,])
colnames(example) <- rank_axes
print(example)
print(head(diagnostics))
write_precise(example,file.path(rank_tables,"example_matrix.tsv"))
write_precise(diagnostics,file.path(rank_tables,"known_maps.tsv"))
cat("Saved",n,"detector checks in",rank_tables,"\n")
