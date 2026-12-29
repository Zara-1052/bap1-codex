# Rscript verification/external/check_88m0104.R
# Discrete membership, overlap counts, both filled CAC channels and
# float32 window products should be identical. Use exact checks.
source("verification/core/compare.R")
source("88_maturation/maturation_sites.R")
data.table::setDTthreads(1L)
prior <- "../reviews/synthesis_maturation/results"
retained <- file.path(mature_work,"retained/synthesis_maturation")
studies <- "../investigations/discordance/results"
samples <- read_tsv(file.path(prior,"mature_input.tsv"))
sha <- function(f) digest::digest(file=f,algo="sha256",serialize=FALSE)
stopifnot(all(samples$bytes==file.size(samples$path)),all(samples$sha256==vapply(samples$path,sha,"")))
manifest <- read_tsv(file.path(prior,"manifest.tsv"))
stopifnot(all(file.size(manifest$file)==manifest$size),all(manifest$sha256==vapply(manifest$file,sha,"")))
tests <- list()
panel <- read_parquet(file.path(studies,"panel.parquet"))
mask <- read_parquet(file.path(studies,"support.parquet"))
weights <- read_parquet(file.path(studies,"weights.parquet"))
stopifnot(all(panel$row==mask$row))
p <- load_mature("panel")
target <- panel[mask$windows,]
key <- c("row","chrom","start","center","end","width","ref","panel","clean","chr_n")
tests$panel <- compare_tables(p[key],target[key],"common interval keys")
w <- load_mature("weights")
original <- weights[weights$row %in% p$row,]
tests$weights <- compare_tables(w[names(original)],original,"raw weight keys",
         c("row","comparison","assignment"),"weight",1e-12,1e-10)
for (name in c("covered_cac","covered_cg","atlas_cac_counts","figure_ids"))
  tests[[name]] <- compare_tables(read_mature(name),file.path(prior,paste0(name,".tsv")),name)
grid <- read_mature("grid")
loss <- read_mature("grid_losses")
stopifnot(sum(grid$atlas)==18698755,sum(grid$valid)==18698728,
          sum(grid$near-grid$usable)==1L,sum(loss$in_panel)==1L)
print(loss[loss$in_panel,])

# Every class × position numerator and denominator in the 6.36M
# oriented CAC union. Compare each nuclear table's contribution above.
lab <- readRDS(file.path(mature_sites,"cac_lab.rds"))
old <- read_npz(file.path(retained,"selected_cac.npz"))
stopifnot(all(old$keys==lab$key),all(old$sources==mature_cells),
          all(old$measured==as.matrix(lab[c("ctrl","mut")])))
for (i in seq_along(mature_cells)) {
  name <- mature_cells[i]
  counts <- readRDS(file.path(mature_sites,paste0("cac_",name,".rds")))
  for (j in 1:2) {
    expected <- old$counts[,i,j]
    if (!all(counts[,j]==expected)) {
      id <- which(counts[,j]!=expected)[1]
      stop(name," ",j," failed at key ",lab$key[id]," values ",counts[id,j]," vs ",expected[id])
    }
  }
  cat(name,length(counts),"exact integers\n")
}
cat(nrow(lab),"site keys and twice that many exact EM percentages\n")
# The laboratory-only calculation also points back to 81d. CG
# averages in that earlier panel can differ by a single binary32 ulp.
for (code in c("cg","cac")) {
  x <- load_mature(code)
  y <- read_parquet(file.path(retained,paste0(code,".parquet")))
  tests[[code]] <- compare_tables(x,y,code,c("row","coverage"))
  z <- x[x$coverage=="lab",]
  for (band in names(bands)) {
    dna <- readRDS(file.path("81_joint_sites/selected",paste0("dna_",band,".rds")))
    names <- if (code=="cg") dna_columns else c("ctrl","mut")
    s <- if (code=="cg") names else paste0("CAC_",names)
    row <- match(z$row,dna$row)
    stopifnot(!anyNA(row),all(dna[[if (code=="cg") "nCG" else "nCAC"]][row]==z[[paste0(band,"_n")]]))
    a <- as.vector(as.matrix(z[paste0(band,"_",names)]))
    b <- as.vector(as.matrix(dna[row,s]))
    tests[[paste(code,band)]] <- compare_tables(data.frame(percent=a),data.frame(percent=b),
           paste(code,band,"81d"),numeric_fields="percent",atol=if (code=="cg") 1e-5 else 0)
  }
}
save_comparison(do.call(rbind,tests),"verification/external/88m0104.tsv")
