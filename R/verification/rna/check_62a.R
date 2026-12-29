# From research/R in mariner_env   Rscript verification/rna/check_62a.R
source("verification/rna/mixture_tables.R")
source("shared/measurements.R")
acquisition <- "../investigations/acquisition/results"
current <- read62("dyad_inputs.tsv")
metadata <- read62("common.tsv",prior62)
pilot <- read62("files_pilot.tsv",prior62)
stopifnot(identical(metadata$chrom,autosomes),setequal(pilot$sample,donors))
if (all(endsWith(current$source,".npz"))) {
  expected <- c(metadata$sha256,pilot$sha256[match(donors,pilot$sample)])
  stopifnot(identical(current$sha256,expected))
}
recorded <- grep("^/data2/codex/research/investigations/",
  readLines("../reviews/mixture_critique/logs/core.log"),value=TRUE)
stopifnot(length(recorded)==8L)
for (line in recorded) {
  pair <- strsplit(line," ",fixed=TRUE)[[1]]
  stopifnot(sha(sub("^/data2/codex/research/","../",pair[1]))==pair[2])
}
libs <- read62("libraries.tsv")
checks <- list(check62("laboratory",libs[1:6],read62("libraries.tsv",acquisition)))
q <- read62("windows.rds")
path <- file.path(acquisition,"windows.parquet")
catalog <- read62("panel_files.tsv",acquisition)
stopifnot(sha(path)==catalog$sha256[catalog$file=="windows.parquet"])
windows <- read_parquet(path,c("chrom","start","n","k4_pool","k4_d","ring_pool","ring_d","ac_pool",
                               "ac_d","flag_both","flag_ac_loss",paste0("gain",screens)))
windows$chrom <- as.integer(sub("chr","",windows$chrom))
windows <- windows[order(windows$chrom,windows$start),]
checks$arms <- check62("ordered windows",q[names(windows)],windows)

# Do the recovered counts agree with the raw classified cytosine counts in
# 01b, independently of the rounded source percentages and the 62a matrix?
d <- read62("dyads.rds")
site_chr <- q$chrom[d$index]
evidence <- list()
for (number in 1:19) {
  chr <- autosomes[number]
  selected <- which(site_chr==number)
  reference <- read_sites(chr)
  index <- match(d$pos[selected],reference$pos)
  stopifnot(!anyNA(index),all(reference$common[index]),length(index)==metadata$dyads[number],
            length(unique(d$index[selected]))==metadata$windows[number])
  for (age in c("P12","adult")) {
    x <- read_counts(age,chr)[index,,c("num_modC","num_C"),drop=FALSE]
    sample <- dimnames(x)[[2]]
    stopifnot(identical(sample,libs$sample_id[libs$stage==age]))
    mod <- x[,,"num_modC"]
    dep <- mod+x[,,"num_C"]
    observed <- d$modified[selected,sample]
    coverage <- d$depth[selected,sample]
    delta <- abs(100*mod/dep-d$stored[selected,sample])
    evidence[[length(evidence)+1L]] <- data.frame(chrom=chr,age=age,pool=sample,dyads=length(index),
      modified_disagreement=colSums(observed!=mod),depth_disagreement=colSums(coverage!=dep),
      max_abs=apply(delta,2,max),outside=colSums(delta>5e-6),row.names=NULL)
  }
  cat(chr,length(index),"dyads across 16 pools\n")
}
evidence <- do.call(rbind,evidence)
write.table(evidence,"verification/rna/62a_counts.tsv",sep="\t",row.names=FALSE,quote=FALSE)
print(colSums(evidence[c("dyads","modified_disagreement","depth_disagreement","outside")]))
stopifnot(sum(evidence$modified_disagreement+evidence$depth_disagreement+evidence$outside)==0L)
write_checks(do.call(rbind,checks),"verification/rna/62a.tsv")
