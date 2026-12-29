# 46_ring_dna/section_46u_cortical_tracks.R
# Do independent cortical profiles mark the sites chosen in cerebellum?
# Unit: one summit, deposited BigWig and window in the native genome build.
# Inputs: 41b reciprocal coordinates, 46d/e sequence lengths and source manifest,
# 46h anchors and the 12 downloaded cortical BigWigs.
# Outputs: 46_ring_dna/tables/external_signal{.rds,.tsv.gz,_qc.tsv,_probes.tsv}
# Working directory: research/R
# Rscript 46_ring_dna/section_46u_cortical_tracks.R

suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
source("shared/precision.R")
tables <- "46_ring_dna/tables"
folder <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/ring_dna/geo")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
sites <- readRDS(file.path(tables,"anchors.rds")) %>% select(panel,row,chrom,center)
mapping <- readRDS("41_development/tables/mm9_coordinates.rds") %>% rename(panel=assay)
files <- bind_rows(read.delim(file.path(tables,"gu_checks.tsv")),
                   read.delim(file.path(tables,"li_checks.tsv"))) %>% filter(endsWith(file,".bw"))
labels <- c(GSM5683973="P21_DNMT3A",GSM5683974="P21_DNMT3A_dN",GSM5005395="P18_IN",GSM5005396="P18_FLAG",
  GSM5683978="P21_Neu_U",GSM5683977="P21_Neu_me3",GSM5683976="P21_Neu_k4",GSM5683975="P21_Neu_IN",
  GSM4209246="P39_me3_WT1",GSM4209247="P39_me3_WT2",GSM4209248="P39_me3_KO1",GSM4209249="P39_me3_KO2")
sizes <- read.delim(file.path(tables,"mm9_sites.tsv"))
lengths9 <- setNames(sizes$length,sizes$chrom)
lengths10 <- GenomeInfoDb::seqlengths(BSgenome.Mmusculus.UCSC.mm10::Mmusculus)
radii <- c(core=200L,near=500L,broad=1000L)
data.table::setDTthreads(1L)

# 1. The Gu tracks require mm9. The Li tracks remain in mm10. Without
# reciprocal placement of both outer bases, leave all mm9 windows missing.
positions <- left_join(sites,mapping,by=names(sites),relationship="one-to-one") %>%
  mutate(mm9_valid=ok2k %in% TRUE & mm9_chrom==chrom)
stopifnot(all(positions$strand=="+"),!anyNA(positions$mm9_valid),
          !anyDuplicated(files$gsm),setequal(files$gsm,names(labels)))
print(count(positions,panel,mm9_valid))

# 2. Batch the decoder calls only. All three window boundaries, the
# whole-window completeness screen and signal means are computed in R.
measure_track <- function(row) {
  path <- file.path(folder,row$file)
  label <- unname(labels[row$gsm])
  stopifnot(digest::digest(file=path,algo="sha256")==row$sha256)
  assembly <- row$assembly
  mapped <- assembly=="mm9"
  lengths <- if (mapped) lengths9 else lengths10
  center <- if (mapped) positions$mm9_center else positions$center
  valid <- if (mapped) positions$mm9_valid else !is.na(center)
  result <- matrix(NA_real_,nrow(positions),3L,dimnames=list(NULL,paste(label,names(radii),sep="_")))
  bw <- reticulate::import("pyBigWig",convert=FALSE)$open(path)
  on.exit(bw$close())
  decode <- reticulate::py_eval(
    "lambda f,c,a,b: __import__('numpy').stack([f.values(c,int(i),int(j),numpy=True) for i,j in zip(a,b)])",
    convert=FALSE)
  probes <- list()
  for (chr in unique(positions$chrom)) {
    i <- which(valid & positions$chrom==chr)
    i <- i[order(center[i])]
    stopifnot(reticulate::py_to_r(bw$chroms(chr))==lengths[chr],
              all(center[i]>=1000 & center[i]<lengths[chr]-1000))
    for (block in split(i,ceiling(seq_along(i)/300))) {
      signal <- array_from_file(decode(bw,chr,as.list(center[block]-1000L),as.list(center[block]+1001L)))
      stopifnot(nrow(signal)==length(block),ncol(signal)==2001L)
      complete <- rowSums(!is.finite(signal))==0L
      if (!any(complete)) next
      stopifnot(min(signal[complete, ])>=0)
      for (j in seq_along(radii)) {
        radius <- radii[j]
        window <- (1001L-radius):(1001L+radius)
        result[block[complete],j] <- rowMeans(signal[complete,window,drop=FALSE])
        if (!complete[1]) next
        k <- block[1]
        exact <- reticulate::py_to_r(bw$stats(chr,as.integer(center[k]-radius),
                 as.integer(center[k]+radius+1L),type="mean",exact=TRUE))[[1]]
        probes[[length(probes)+1L]] <- data.frame(label,chr,index=k,center=center[k],radius,
                                    value=result[k,j],exact)
      }
    }
  }
  tests <- bind_rows(probes)
  error <- abs(tests$value-tests$exact)
  if (any(error>1e-6+1e-6*abs(tests$exact))) {print(tests[which.max(error), ]);stop(label)}
  stopifnot(all(rowSums(is.finite(result)) %in% c(0,3)),mean(complete.cases(result))>.9)
  qc <- data.frame(gsm=row$gsm,label,assembly,source=row$sha256,valid=sum(valid),
                   measured=sum(complete.cases(result)),checks=nrow(tests))
  print(qc[c("label","assembly","valid","measured","checks")])
  list(values=as.data.frame(result),probes=tests,qc=qc)
}
profiles <- parallel::mclapply(seq_len(nrow(files)),function(j) measure_track(files[j, ]),
                               mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(profiles,is.list,TRUE))
if (length(bad)) {print(files$gsm[bad]);stop(profiles[[bad[1]]])}
signal <- bind_cols(positions,bind_cols(lapply(profiles,"[[","values")))
saveRDS(signal,file.path(tables,"external_signal.rds"))
# Recreate the decimal exchange separately for the 44-series contrasts.
write_precise(signal,file.path(tables,"external_signal.tsv.gz"),digits=9)
write_precise(bind_rows(lapply(profiles,"[[","qc")),file.path(tables,"external_signal_qc.tsv"))
write_precise(bind_rows(lapply(profiles,"[[","probes")),file.path(tables,"external_signal_probes.tsv"))
cat(nrow(signal),"summits by",nrow(files),"cortical profiles saved in",tables,"\n")
