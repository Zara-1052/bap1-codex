# 29_normal_reference/section_29no05_age_counts.R
# How can two normal ages inform a comparison between adult mutant and control cerebellum?
# Unit    one library at a coding gene, an eligible block or an H2AK119ub gain summit
# Inputs  29c11–12 counts, 29c14 eligible genes, 29c08 block boundaries, 29mp01 sequence content and 29l3 active summits
# Outputs 29_normal_reference/tables/ three count and rate objects, source libraries and exact keys
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no05_age_counts.R

library(data.table)
setDTthreads(1L)
source("29_normal_reference/age_measurements.R")
out <- normal_root
genes <- fread(file.path(study_tables,"coding_methyl_forms.tsv.gz"),dec=".")
blocks <- fread(file.path(study_tables,"me1_blocks_positions.tsv.gz"),dec=".")
sites <- readRDS("29_polycomb/tables/rebalance/d.rds")
site_key <- fread(file.path(study_tables,"count_sites.tsv.gz"))
sequence <- as.data.table(tsv_decimal("29_me1_prediction/tables/me1_predictor_basis.tsv.gz",
                  c("id","retained_bp","GC","CG","hidden","unresolved")))
stopifnot(identical(sequence$id,genes$id),all(genes$retained_bp==sequence$retained_bp))
genes <- cbind(genes,sequence[,.(GC,CG,hidden,unresolved)])
stopifnot(!anyDuplicated(names(genes)),!anyDuplicated(genes$id),nrow(genes)==17936L,
          !anyDuplicated(blocks$block),!anyDuplicated(site_key$landmark))
index <- match(sites$landmark,site_key$landmark)
stopifnot(length(index)==4752L,!anyNA(index),!anyDuplicated(index),
          identical(sites$chrom,site_key$chrom[index]),all(sites$center==site_key$center[index]))

# 29no05.1  Separate the external age contrast from the genotype contrasts ----
# The four external male samples span P12 to P94. Bap1 H3K27me1
# spans adult P63 and P78 collections. The 'early' and 'adult'
# panels measure H3K27me3 and provide separate outcomes.
meta <- list()
for (assay in assays) {
  m <- fread(file.path(study_tables,paste0("coding_",assay,"_libraries.tsv")))
  groups <- if (assay=="normal") c("P12","P94") else c("ctrl","mut")
  n <- if (assay=="normal") 2L else 4L
  stopifnot(identical(m$condition,rep(groups,each=n)),all(m$rep==rep(seq_len(n),2L)),
            !anyDuplicated(m$key),all(m$map30>0))
  meta[[assay]] <- m
}
stopifnot(all(meta$normal$sex=="male"),all(meta$normal$age==meta$normal$condition),
       identical(meta$me1$age,rep(c("P63","P63","P78","P78"),2L)),
       !any(meta$normal$key %in% meta$me1$key),!any(meta$normal$collection %in% meta$me1$collection))
roster <- rbindlist(meta,idcol="mark",fill=TRUE)
roster <- roster[,.(key,condition,age,sex,rep,collection,map30,mark)]
print(roster)
write_precise(roster,file.path(out,"normal_course_sources.tsv"))

# 29no05.2  Retrieve the 4,001 bp midpoint counts from each library ----
# The original file has additional windows. Use the same
# summit set throughout and compare the full count depth and
# fragment digest before combining any pair of samples.
site_counts <- function(m) {
  vapply(seq_len(nrow(m)),function(i) {
    file <- file.path(study_tables,"counts",paste0(m$key[i],".rds"))
    z <- readRDS(file)
    stopifnot(z$sample$key==m$key[i],z$sample$sha256==m$sha256[i],z$depths["map30"]==m$map30[i])
    z$values$sites[index,"map30_local"]
  },integer(nrow(sites)))
}
example <- site_counts(meta$normal)
colnames(example) <- meta$normal$key
print(head(cbind(sites[,.(landmark,chrom,center)],as.data.table(example))))

# 29no05.3  Put depth and width in the denominator only once ----
# Fixed-width windows use CPM. Genes and blocks use fragments
# per kb per million mapped fragments. Retain counts so the
# half-fragment adjustment can be applied before scaling.
for (scope in c("sites","genes","blocks")) {
  d <- switch(scope,sites=sites,genes=genes,blocks=blocks)
  count <- rate <- list()
  for (key in assays) {
    m <- meta[[key]]
    if (scope=="sites") {
      n <- if (key=="normal") example else site_counts(m)
      scaled <- n*1e6
    } else {
      tag <- if (scope=="genes") "coding_" else "me1_blocks_"
      q <- fread(file.path(study_tables,paste0(tag,key,"_counts.tsv.gz")))[mode=="map30"]
      if (scope=="genes") {
        q <- q[scope=="coding"]
        stopifnot(!anyDuplicated(q$id))
        q <- q[match(d$id,id)]
        width <- d$retained_bp
      } else {
        stopifnot(all(q$block==d$block))
        width <- d$bp
      }
      stopifnot(identical(q$id,d$id),all(q$bp==width),all(width>0))
      n <- as.matrix(q[,m$key,with=FALSE])
      scaled <- n*1e9/width
    }
    colnames(n) <- colnames(scaled) <- m$key
    stopifnot(nrow(n)==nrow(d),all(n>=0),all(n==floor(n)))
    count[[key]] <- n
    rate[[key]] <- sweep(scaled,2L,m$map30,"/")
    cat(scope,key,nrow(n),"locations,",sum(n==0),"zero counts of",length(n),"\n")
  }
  saveRDS(list(d=d,count=count,rate=rate,meta=meta),file.path(out,paste0(scope,"_measurements.rds")))
}
cat("Saved counts and rates in",out,"\n")
