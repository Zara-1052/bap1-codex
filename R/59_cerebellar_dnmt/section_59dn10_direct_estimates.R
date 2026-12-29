# 59_cerebellar_dnmt/section_59dn10_direct_estimates.R
# Can a direct lookup from enzyme activity and genomic sequence reproduce the fitted slopes?
# Unit: an observed locus in screen 11, in the independent recomputation.
# Inputs: Gao supplement, mm10 FASTA and index, 45l windows, 59dn01 calls and 04 splits.
# Outputs: 59_cerebellar_dnmt/tables/replication.tsv, direct_sequences.tsv and activity_check.tsv.gz.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn10_direct_estimates.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/cerebellar_profiles.R")
source("53_sequence/sequence_preferences.R")
scores <- dnmt_scores()
windows <- readRDS("45_acquisition/tables/windows.rds")
splits <- read.delim(file.path(dnmt_tables,"splits.tsv.gz"),check.names=FALSE)
reference <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
stopifnot(file.exists(reference),file.exists(paste0(reference,".fai")))

# 1. Treat each orientation as a possible substrate. Divide the
# log reaction by its population SD over all 4,096 words before
# subtracting the reverse-complement score. Centering cancels.
protein <- supplement("dnmt","PMC7335073","MOESM4")
activity <- readxl::read_excel(protein,sheet="Activity data",range="A5:B4100",
                      col_names=FALSE,.name_repair="minimal")
context <- gsub(" ","",activity[[1]],fixed=TRUE)
opposite <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(scores$word)))
log_activity <- log(activity[[2]][match(scores$word,context)])
sd_all <- sqrt(mean((log_activity-mean(log_activity))^2))
scaled <- log_activity/sd_all
contrast <- scaled-scaled[match(opposite,scores$word)]
check <- data.frame(word=scores$word,opposite,direct=contrast,saved=scores$A)
stopifnot(!anyDuplicated(context),max(abs(check$direct-check$saved))<1e-11)
print(head(check))
write_precise(check,file.path(dnmt_tables,"activity_check.tsv.gz"))

# 2. Rebuild the five window sets without using the precomputed
# chromatin flags. All comparisons below use the first control split.
both <- windows$k4_pool>=10 & windows$ring_pool>=10 & windows$k4_d>.5 & windows$ring_d>.5
ac_loss <- windows$ac_pool>=10 & windows$ac_d< -.5
masks <- list(gain=windows$gain11,gain_KR=windows$gain11 & both & !ac_loss,
       gain_Aclow=windows$gain11 & ac_loss & !both,loss=windows$loss11,
       loss_Aclow=windows$loss11 & ac_loss & !both)
check_chromosome <- function(chr) {
  d <- dnmt_panel(chr)
  region <- d$pos%/%500L*500L
  measurements <- list()
  for (group in names(masks)) {
    starts <- windows$start[windows$chrom==chr & masks[[group]]]
    here <- region %in% starts
    stopifnot(identical(here,dnmt_member(d$tags,group,"11")))
    if (group=="gain") take <- which(here)
    for (j in 1:4) {
      z <- d$g[here,j,,]
      n <- z[,,"n"]
      ok <- rowSums(n)>0
      y <- 100*rowMeans(z[,,"m"]/n,na.rm=TRUE)[ok]
      measurements[[paste("observed",group,dnmt_names[j],"T")]] <- y
    }
  }

  # 3. Start from FASTA rather than a word code. Insert CG at
  # the 21 bp shift even when the native center is different.
  position <- d$pos[take]
  region_to_read <- GenomicRanges::GRanges(chr,IRanges::IRanges(start=1L,end=max(position)+26L))
  sequence <- Rsamtools::scanFa(Rsamtools::FaFile(reference),param=region_to_read)[[1]]
  strings <- function(a,b) as.character(Biostrings::Views(sequence,start=a,end=b))
  word <- strings(position-2L,position+5L)
  near <- paste0(strings(position+19L,position+21L),"CG",strings(position+24L,position+26L))
  center <- match(word,scores$word)
  offset <- match(near,scores$word)
  stopifnot(all(center-1L==d$code[take]),all(offset-1L==d$near[take]))
  x <- cbind(1,as.matrix(scores[center,c("A","B","TM","D1")]),as.matrix(scores[offset,c("A","TM")]))
  # Fit the paired difference and the residual of whichever sides
  # were observed against the independently measured He dyad mean.
  he <- d$he[take,,,]
  ref <- rowMeans(he[,,,"m"]/he[,,,"n"])
  for (j in 1:5) {
    n <- d$g[take,j,,"n"]
    z <- d$g[take,j,,"m"]/n
    paired <- rowSums(n>0)==2L
    delta <- 100*(z[,1]-z[,2])
    measurements[[paste("paired gain",dnmt_names[j],"A")]] <- cbind(x,delta)[paired,]
    if (j==5) next
    known <- rowSums(n>0)>0 & is.finite(ref)
    gap <- rowMeans(sweep(z-ref,2,c(200,-200),"*"),na.rm=TRUE)
    measurements[[paste("He gain",dnmt_names[j],"A")]] <- cbind(x,gap)[known,]
  }
  cat(chr,length(center),"central and displaced sequences retrieved\n")
  list(results=measurements,terms=data.frame(chrom=chr,gains=length(center),words=length(unique(word)),
          shifted=length(unique(near))))
}
parts <- parallel::mclapply(autosomes,check_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])
write_precise(bind_rows(lapply(parts,"[[","terms")),file.path(dnmt_tables,"direct_sequences.tsv"))

# 4. Ordinary least squares on individual rows and the direct mean
# test the 19-chromosome calculation. Preserve the rounding applied
# to the original ten-digit internal comparison as a separate field.
comparison <- lapply(names(parts[[1]]$results),function(key) {
  name <- strsplit(key," ",fixed=TRUE)[[1]]
  pieces <- lapply(parts,function(x) x$results[[key]])
  if (name[4]=="T") {
    input <- unlist(pieces,use.names=FALSE)
    n <- length(input)
    direct <- mean(input)
  } else {
    input <- do.call(rbind,pieces)
    n <- nrow(input)
    fit <- lm.fit(input[,1:7],input[,8])
    stopifnot(fit$rank==7L)
    direct <- unname(fit$coefficients[2])
  }
  earlier <- with(splits,mode==name[1] & group==name[2] & sample==name[3] & metric==name[4])
  saved <- splits[["11"]][earlier]
  stored <- as.numeric(sprintf("%.10g",saved))
  stopifnot(length(saved)==1L,abs(direct-saved)<1e-7,abs(direct-stored)<1e-7)
  data.frame(mode=name[1],group=name[2],sample=name[3],metric=name[4],n,direct,stored,
                 absolute_difference=abs(direct-stored))
})
independent <- bind_rows(comparison)
print(independent)
write_precise(independent,file.path(dnmt_tables,"replication.tsv"))
cat(nrow(independent),"direct comparisons saved in",dnmt_tables,"\n")
