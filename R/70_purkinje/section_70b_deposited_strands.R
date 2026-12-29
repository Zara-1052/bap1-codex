# 70_purkinje/section_70b_deposited_strands.R
# How does DNA signal coverage differ between adult WT and Tet triple knockout?
# Unit: an oriented mm10 CpG at four developmental or perturbation states.
# Inputs: eight 70a BigWigs, 01b sites and the original GENCODE vM25 BED.
# Outputs: 70_purkinje/grid/chr*.rds, tables/{grid.tsv,track_ranges.tsv,
# BED_selection.tsv.gz,body_signals.tsv.gz} and historical/tet_ko_gene_signal.tsv
# Working directory: research/R
# Rscript 70_purkinje/section_70b_deposited_strands.R

suppressPackageStartupMessages(library(dplyr))
source("70_purkinje/strand_profiles.R")
source("shared/precision.R")
root <- "70_purkinje"
tables <- file.path(root,"tables")
for (name in c("grid","historical")) dir.create(file.path(root,name),showWarnings=FALSE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
folder <- file.path(work,"retained/development/purkinje")
lab <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/biomodal/downstream")
bed <- file.path(lab,"modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz")
files <- read.delim(file.path(tables,"track_groups.tsv"))
sizes <- read.delim("04_reference/tables/sequence.tsv")
auto <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. Restore the actual gene set before using the supplied signal
# table for any comparison. The earlier analysis included chrX and
# kept the first symbol after filtering by chromosome and length.
all_genes <- read.delim(bed) %>% transmute(gene=Name,chr=paste0("chr",Chromosome),
                        start=Start+1L,end=End,width=End-Start,source_row=row_number())
eligible <- all_genes$chr %in% c(auto,"chrX") & all_genes$width>=500L
duplicate <- rep(FALSE,nrow(all_genes))
duplicate[eligible] <- duplicated(all_genes$gene[eligible])
included <- eligible & !duplicate & !is.na(all_genes$gene) & all_genes$gene!=""
genes <- all_genes[included, ]
print(table(eligible,duplicate,included))
print(head(genes))
write_precise(data.frame(all_genes,eligible,duplicate,included),file.path(tables,"BED_selection.tsv.gz"))

# 2. Read both marks at exactly the same one-base coordinates in
# each track pair. The four-stage matched comparison uses autosomes.
# The historical full-gene comparison also needs adult chrX.
read_stage <- function(chr,age) {
  names <- files$file[files$age==age]
  stopifnot(identical(files$mark[files$age==age],pc_marks))
  y <- lapply(names,function(name) read_bigwig(file.path(folder,name),chr))
  stopifnot(identical(y[[1]]$start,y[[2]]$start),all(diff(y[[1]]$start)>0L))
  for (data in y) stopifnot(all(data$end-data$start==1L),
          attr(data,"chrom_length")==sizes$length[match(chr,sizes$chrom)])
  values <- cbind(m=y[[1]]$value,h=y[[2]]$value)
  # The early strict [0,1] test stopped on tiny negative values.
  # Keep them for source equivalence and report their location.
  ranges <- bind_rows(lapply(pc_marks,function(mark) {
    z <- values[,mark]
    bad <- which(z<0 | z>1)
    data.frame(chrom=chr,age,mark,n=length(z),outside=length(bad),minimum=min(z),maximum=max(z),
               first=y[[1]]$start[bad[1]],first_value=z[bad[1]])
  }))
  stopifnot(all(is.finite(values)),min(values)>= -1e-5,max(values)<=1.00001,
            max(rowSums(values))<=1.00001)
  list(pos=y[[1]]$start,values=values,ranges=ranges)
}

# 3. Match against the ordered C and G of each reference CpG.
# Record an off-reference interval separately. Never replace its
# absence from the reference grid with an observed zero.
place_chromosome <- function(chr) {
  is_auto <- chr %in% auto
  gene <- genes[genes$chr==chr, ]
  if (is_auto) {
    pos <- read_sites(chr)$pos
    target <- as.vector(rbind(pos,pos+1L))
    raw <- array(NA_real_,c(length(pos),2L,4L,2L),
        dimnames=list(NULL,c("plus","minus"),pc_stages,pc_marks))
  }
  summary <- extremes <- list()
  for (age in if (is_auto) pc_tracks else c("adult","tko")) {
    values <- read_stage(chr,age)
    extremes[[age]] <- values$ranges
    loc <- values$pos
    q <- values$values
    if (is_auto) {
      idx <- match(loc,target)
      ok <- !is.na(idx)
      if (mean(ok)<.995) stop(chr," ",age," check coordinate convention at ",loc[which(!ok)[1]])
      k <- match(age,pc_tracks)
      for (mark in pc_marks) {
        strand <- rep(NA_real_,length(target))
        strand[idx[ok]] <- q[ok,mark]
        raw[,,k,mark] <- matrix(strand,ncol=2L,byrow=TRUE)
      }
      m <- q[,"m"]
      h <- q[,"h"]
      summary[[age]] <- data.frame(chrom=chr,age,n_reference=length(pos),records=length(loc),
             n_off=sum(!ok),n_plus=sum(idx[ok] %% 2L==1L),n_both=sum(complete.cases(raw[,,k,"m"])),
             mean_m=mean(m),mean_h=mean(h),n_h_zero=sum(h==0),n_h_one=sum(h==1),
             n_vertices=sum(h==1 | (h==0 & (m==0 | m==1))))
    }
    # 4. Reproduce the historical per-base denominator even though
    # only the recorded strand positions can carry a nonzero score.
    if (age %in% c("adult","tko")) {
      name <- if (age=="adult") "wt" else "ko"
      body <- historical_body(gene,loc,q)
      names(body) <- paste0(c("n","re_mc","re_hmc","re_ratio","unfloored"),"_",name)
      gene <- cbind(gene,body)
    }
  }
  qc <- bind_rows(summary)
  if (is_auto) {
    common <- Reduce("&",lapply(pc_stages,function(k) is.finite(raw[,,k,"m"])))
    qc$n_strands_common <- sum(common)
    qc$n_dyads_common <- sum(rowSums(common)>0)
    qc$n_dyads_both <- sum(rowSums(common)==2L)
    saveRDS(list(pos=pos,raw=raw),file.path(root,"grid",paste0(chr,".rds")))
    cat(chr,length(pos),"reference dyads,",sum(common),"common strands\n")
  }
  list(qc=qc,genes=gene,extremes=bind_rows(extremes))
}
result <- parallel::mclapply(c(auto,"chrX"),place_chromosome,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(result,is.list,TRUE))
if (length(bad)) stop("Chromosome ",bad[1]," ",result[[bad[1]]])
collect <- function(key) bind_rows(lapply(result,"[[",key))
quality <- collect("qc")
ranges <- collect("extremes")
measurements <- collect("genes") %>% arrange(source_row)
stopifnot(identical(genes$source_row,measurements$source_row))
write_precise(quality,file.path(tables,"grid.tsv"))
write_precise(ranges,file.path(tables,"track_ranges.tsv"))
write_precise(measurements,file.path(tables,"body_signals.tsv.gz"))
print(quality %>% group_by(age) %>% summarise(across(c(records,n_off,n_both,n_strands_common),sum)))
print(head(filter(ranges,outside>0)))

# 5. The historical export rounded the raw change independently
# from each ratio. Preserve that ordering for the later symbol join.
legacy <- measurements %>% transmute(gene,chr,start,end,mc_wt=round(re_mc_wt,6),mc_ko=round(re_mc_ko,6),
      hmc_wt=round(re_hmc_wt,6),hmc_ko=round(re_hmc_ko,6),ratio_wt=round(re_ratio_wt,6),
      ratio_ko=round(re_ratio_ko,6),delta_ratio_tet=round(re_ratio_ko-re_ratio_wt,6))
print(filter(legacy,gene=="Lypla1"))
# For this six-decimal product preserve the text export as well.
# A 17-digit print of round(x,6) can differ in the last binary bit
# from re-reading its six-decimal text. The full input is in body_signals.
write.table(legacy,file.path(root,"historical/tet_ko_gene_signal.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)
cat(nrow(legacy),"gene estimates including chrX in",root,"\n")
