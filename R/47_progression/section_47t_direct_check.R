# 47_progression/section_47t_direct_check.R
# Do the four laboratory reports and direct reads of the BigWigs
# support the same activity ranking and the same signed changes?
# Unit: one gene and its CpG positions shared across all 32 tracks.
# Inputs: original DMR BEDs, vM25 GTF, two masks, Zhao P20, 01 library
# paths and the proposed 47l comparison. Outputs: 47_progression/direct/
# quintiles.tsv, cpg_check.tsv, calls.tsv.gz, ranking.tsv, chosen.tsv,
# checked_dyads.rds and missing.tsv. Working directory: research/R
# Rscript 47_progression/section_47t_direct_check.R

suppressPackageStartupMessages(library(dplyr))
source("shared/formats.R")
source("shared/intervals.R")
source("shared/precision.R")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
mariner <- file.path(repos,"mariner_hi-c")
releases <- c(P12=file.path(repos,"early-modality/Results"),
               adult=file.path(mariner,"biomodal/downstream/modality/outputs/run-5/outputs_CG/Results"))
masks <- file.path(mariner,c("tads/cre_artifact_blacklist.bed","abc/reference/mm10_merged_blacklist.bed"))
p20 <- file.path(work,"downloads/nuclear/GSE339012_H3K27ac_IVEd14_ctrl.bigwig")
gtf <- file.path(mariner,"abc/reference/gencode.vM25.annotation.gtf.gz")
out <- "47_progression/direct"
dir.create(out,showWarnings=FALSE)
keys <- c("chrom","Start","End","Name")
meta <- readRDS("01_measurements/tables/library_qc.rds")
sample <- arrange(meta,stage,sample_id,.locale="C")
data.table::setDTthreads(2L)

# 1. Visit each DMR file directly. Take the sign of the difference
# between the two released means, without rounding either input.
read_effect <- function(age,mark) {
  file <- Sys.glob(file.path(releases[[age]],"gencode.vM25.mouse.genes.annotation",
                            "DMR_*",paste0("DMR_",mark,"_control__mutant_*.bed")))
  stopifnot(length(file)==1)
  pd <- reticulate::import("pandas",convert=FALSE)
  x <- reticulate::py_to_r(pd$read_table(file)) %>%
    transmute(chrom=paste0("chr",Chromosome),Start,End,Name,
              effect=mean_mod_group_2-mean_mod_group_1,hit=dmr_qvalue<.05)
  stopifnot(!anyDuplicated(x[keys]))
  names(x)[5:6] <- paste(age,mark,c("effect","hit"),sep="_")
  x
}
early <- inner_join(read_effect("P12","mc"),read_effect("P12","hmc"),by=keys,relationship="one-to-one")
late <- inner_join(read_effect("adult","mc"),read_effect("adult","hmc"),by=keys,relationship="one-to-one")
both <- inner_join(early,late,by=keys,relationship="one-to-one") %>%
  mutate(early=P12_mc_hit & P12_hmc_hit,adult=adult_mc_hit & adult_hmc_hit,
         upH=early & P12_mc_effect<0 & P12_hmc_effect>0,
         switch=upH & adult & adult_mc_effect>0 & adult_hmc_effect<0,
         persist=upH & adult & adult_mc_effect<0 & adult_hmc_effect>0)
print(summarise(both,n=n(),joint=sum(early & adult),switch=sum(switch),persist=sum(persist)))
write_precise(both,file.path(out,"calls.tsv.gz"))

# 2. Check the full annotation, recording both zero-based endpoints
# including the last base. For masking and BigWig queries convert
# End back to end-exclusive by adding one.
x <- rtracklayer::import(gtf,format="gtf",feature.type="gene")
annotation <- data.frame(id=x$gene_id,Name=x$gene_name,chrom=as.character(GenomeInfoDb::seqnames(x)),
    Start=BiocGenerics::start(x)-1L,End=BiocGenerics::end(x)-1L,type=x$gene_type) %>%
  filter(type=="protein_coding",chrom %in% paste0("chr",1:19))
panel <- inner_join(filter(both,upH),annotation,by=keys,relationship="one-to-one")
probe <- transmute(panel,chrom,start=Start,end=End+1L)
read_mask <- function(file) data.table::fread(file,header=FALSE,select=1:3,
                                     col.names=c("chrom","start","end"),data.table=FALSE)
cre <- overlaps_bed(probe,read_mask(masks[1]))
artifact <- overlaps_bed(probe,read_mask(masks[2]))
print(table(cre,artifact))
clean <- panel[!cre & !artifact,]
bw <- reticulate::import("pyBigWig",convert=FALSE)$open(p20)
clean$P20 <- vapply(seq_len(nrow(clean)),function(i)
  reticulate::py_to_r(bw$stats(clean$chrom[i],as.integer(clean$Start[i]),as.integer(clean$End[i]+1L),
                                     type="mean",exact=TRUE))[[1]],0)
bw$close()
stopifnot(!anyNA(clean$P20),!anyDuplicated(clean$id))

# 3. Use the proposed 20-CpG eligibility list here. Independently
# measure the omitted gene below. A tie-free ordering gives the first
# 245 genes in the first group and 244 in each subsequent group.
proposed <- data.table::fread("47_progression/tables/switch_genes.tsv.gz",data.table=FALSE) %>% filter(early_class)
stopifnot(all(proposed$id %in% clean$id))
omitted <- anti_join(clean,proposed,by="id")
ordered <- semi_join(clean,proposed,by="id") %>% arrange(P20)
stopifnot(!anyDuplicated(ordered$P20),nrow(ordered)==nrow(proposed),
          max(abs(log2(ordered$P20+.01)-proposed$d14[match(ordered$id,proposed$id)]))<1e-6)
ordered$group <- pmax(1L,ceiling((seq_len(nrow(ordered))-1)/((nrow(ordered)-1)/5)))
quintiles <- ordered %>% group_by(group) %>% summarise(n=n(),switch=sum(switch),persist=sum(persist),
                           minimum=min(P20),maximum=max(P20),.groups="drop")
print(quintiles)
write_precise(ordered,file.path(out,"ranking.tsv"))
write_precise(quintiles,file.path(out,"quintiles.tsv"))

# 4. The original reviewer drew eight rows without replacement in
# each fifth using an MT19937 stream specific to that fifth. Recreate
# the permutation using that generator and keep the sampled gene IDs.
np <- reticulate::import("numpy",convert=FALSE)
draw <- function(k) {
  group <- ordered[ordered$group==k,]
  generator <- np$random$RandomState(as.integer(331L+k))
  i <- array_from_file(generator$choice(nrow(group),8L,replace=FALSE))+1L
  group[i,]
}
chosen <- bind_rows(lapply(1:5,draw))
write_precise(chosen,file.path(out,"chosen.tsv"))

# 5. For each gene intersect all measured cytosine positions, keeping
# zeros and using equal weight per common dyad. Store the raw matrix
# so any reported adult effect can be inspected by site and pool.
read_dyads <- function(gene) {
  profiles <- list()
  for (mark in c("mc","hmc")) for (i in seq_len(nrow(sample))) {
    path <- file.path(repos,sample[[mark]][i])
    z <- read_bigwig(path,gene$chrom,gene$Start,gene$End+1L)
    stopifnot(all(z$end-z$start==1),!anyDuplicated(z$start))
    profiles[[paste0(sample$sample_id[i],"_",mark)]] <- setNames(z$value,z$start)
  }
  common <- Reduce(intersect,lapply(profiles,names))
  values <- do.call(cbind,lapply(profiles,function(z) unname(z[common])))
  rownames(values) <- common
  values
}
omitted$sites <- vapply(seq_len(nrow(omitted)),function(i) nrow(read_dyads(omitted[i,])),integer(1))
stopifnot(all(omitted$sites<20))
print(omitted[c("id","Name","sites")])
write_precise(omitted,file.path(out,"missing.tsv"))
measurements <- rows <- list()
for (i in seq_len(nrow(chosen))) {
  gene <- chosen[i,]
  measured <- read_dyads(gene)
  measurements[[gene$id]] <- measured
  comparison <- proposed[match(gene$id,proposed$id),]
  stopifnot(nrow(measured)==comparison$ncg)
  for (age in c("P12","adult")) for (mark in c("mc","hmc")) {
    pools <- sample[sample$stage==age,]
    means <- colMeans(measured[,paste0(pools$sample_id,"_",mark),drop=FALSE])
    direct <- 100*(mean(means[pools$condition=="mutant"])-mean(means[pools$condition=="control"]))
    stored <- comparison[[paste0(age,"_",mark,"_common")]]
    if (abs(direct-stored)>=2e-5) stop(gene$id," ",direct," compared with ",stored)
    rows[[paste(i,age,mark)]] <- data.frame(id=gene$id,name=gene$Name,group=gene$group,
                                         age,mark,n=nrow(measured),direct,stored)
  }
}
check <- bind_rows(rows)
cat(nrow(check),"effect comparisons. Largest absolute gap",max(abs(check$stored-check$direct)),"points\n")
saveRDS(measurements,file.path(out,"checked_dyads.rds"))
write_precise(check,file.path(out,"cpg_check.tsv"))
cat("Saved raw checks and sample draws in",out,"\n")
