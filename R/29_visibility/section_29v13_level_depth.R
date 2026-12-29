# 29_visibility/section_29v13_level_depth.R
# Does the extra coverage of the full index explain H3K36me2–H3K27me3 co-enrichment?
# Unit    one summit or retained internal block per adult library, then one whole-library depth draw
# Inputs  29l0 observed sites, 29c15 block measurements, 29v07/10 counts, 29v05 mappings and mm10
# Outputs 29_visibility/tables/ level_input.rds, k36_visibility_draws.tsv and level_hashes.tsv
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v13_level_depth.R

library(data.table)
setDTthreads(1L)
source("29_visibility/depth_draws.R")
input <- readRDS("29_polycomb/tables/connected/four_input.rds")
blocks <- readRDS("29_coding/tables/profiles_initial_map30.rds")
parts <- fread("29_coding/tables/me1_blocks_parts.tsv.gz")
genes <- fread(file.path(out,"within_mask_adult_counts.tsv.gz"))[panel=="block"]
units <- fread(file.path(window_path,"mask_units.tsv.gz"))[,row:=.I][panel=="summit"]
samples <- fread(file.path(out,"mask_adult_metrics.tsv"))[order(condition,rep)]
genome <- file.path(work,"reference_data/mm10.fa")
seed <- 632770L
trials <- 20L
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 29v13.1  Keep sequence and location on the same scale as the measurement ----
# Compute GC and CG densities over the exact 4,001 bp, without
# rounding the center or borrowing the 1,001 bp matching features.
d <- as.data.table(input$sites)
summits <- d[,.(landmark,chrom,start=center-2000L,end=center+2001L,bp=4001L,
                hidden,location=log1p(tss_dist),population="exact")]
setnames(summits,"landmark","key")
span <- GenomicRanges::GRanges(summits$chrom,IRanges::IRanges(summits$start+1L,summits$end))
bases <- Rsamtools::scanFa(genome,param=span)
summits[,GC:=as.numeric(Biostrings::letterFrequency(bases,"GC"))/bp]
summits[,CG:=Biostrings::vcountPattern("CG",bases,fixed=TRUE)/bp]
rows <- units[match(summits$key,key)]
stopifnot(all(rows$chrom==d$chrom),all(abs(rows$hidden_fraction-summits$hidden)<1e-14))

# 29v13.2  Compare blocks within expressed genes with internal support ----
# Each gene needs two eligible internal blocks so that subtracting
# its own mean can reveal positional differences.
b <- copy(blocks$blocks)
b[,n_internal:=sum(internal),by=id]
use <- which(b$expressed & b$internal & b$n_internal>=2L)
body <- b[use,.(block,id,chrom,start,end,bp,hidden,GC,CG,location=midpoint,population="gene_interior")]
body[,key:=as.character(block)]
stopifnot(nrow(body)==11509L,uniqueN(body$id)==1451L,nrow(summits)==4752L)
areas <- rbind(summits,body,fill=TRUE)
print(areas[,.(units=.N,mean_hidden=mean(hidden),median_bp=median(bp)),by=population])
pieces <- parts[block %in% body$block]
i <- match(pieces$block,body$block)
stopifnot(all(body$id[i]==pieces$id))
segments <- rbind(summits[,.(chrom,start,end,row=.I)],
                  pieces[,.(chrom,start,end,row=i+nrow(summits))])
stopifnot(all(rowsum(segments$end-segments$start,segments$row)==areas$bp),
          all(segments$chrom==areas$chrom[segments$row]))

# 29v13.3  Recount both references, then thin full to each library's own hard depth ----
# Unlike 29v12, this test preserves the between-library depth
# differences in the original hard mapping. Draw once per fragment
# and apply the selection across all summit and block overlaps.
block_rows <- match(body$key,genes$key)
stopifnot(!anyNA(block_rows),identical(samples$run,blocks$samples$adult$key),
         identical(samples$run,input$samples$key[input$samples$assay=="adult"]))
one_draw_set <- function(index) {
  sample <- samples[index]
  id <- sample$run
  spots <- read_paired_spots(id)
  previous <- readRDS(file.path(out,"adult_counts",paste0(id,".rds")))
  observed <- list()
  for (ref in mask_labels) {
    hits <- midpoint_hits(spots,ref,segments)
    direct <- rowsum(hits$after-hits$before,segments$row)[,1L]
    known <- c(previous[rows$row,ref],genes[[paste0(id,"_",ref)]][block_rows])
    if (any(direct!=known)) stop("Recount ",id," ",ref," ",areas$key[which(direct!=known)[1]])
    stopifnot(length(hits$ids)==sample[[ref]])
    observed[[ref]] <- direct
  }
  stopifnot(ref=="full",sample$hard<sample$full)
  num <- as.integer(sub("^SRR","",id))
  thinned <- thin_spots(hits,sample$hard,c(seed,num),trials,segments$row)
  check <- thinned$checks[,.(trial,run=id,hard=sample$hard,full=sample$full,used,
                all_regions=nrow(areas),zero,direct_check,selected_sha,counts_sha)]
  cat(id,sample$hard,"of",sample$full,"fragments per draw\n")
  list(observed=observed,thin=thinned$draws,check=check)
}
counts <- parallel::mclapply(seq_len(nrow(samples)),one_draw_set,mc.cores=workers,mc.preschedule=FALSE)
if (any(vapply(counts,inherits,TRUE,"try-error"))) stop("Inspect individual recount")
summary <- rbindlist(lapply(counts,"[[","check"))
write_precise(summary[,!c("selected_sha","counts_sha")],file.path(out,"k36_visibility_draws.tsv"))
write_precise(summary[,.(key=run,reference="full",trial,selected_sha,counts_sha)],file.path(out,"level_hashes.tsv"))
saveRDS(list(areas=areas,samples=samples,use=use,counts=counts),file.path(out,"level_input.rds"))
cat("Saved",nrow(summary),"thinnings and full measurements at",nrow(areas),"locations in",out,"\n")
