# 27_esc/section_27r_scale_invariance.R
# Can the ESC spike distinguish a smaller domain increase from a loss?
# What could the same class shares mean in the adult cerebellum?
# Unit: a difference of two KO/WT log2 changes, or a technical omission.
# Inputs: 27e fly counts, 27o–q class memberships and 22e adult date effects.
# Outputs: tables/composition/ contrasts, block SEs, chromosome deletion
# ranges, and conditional scale scenarios for each WT peak definition.
# Working directory: research/R
# Rscript 27_esc/section_27r_scale_invariance.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("27_esc/composition_groups.R")
root <- "27_esc/tables"
out <- file.path(root,"composition")
meta <- fread(file.path(root,"calibration/conway_ev_scales.tsv"))
blocks <- fread(file.path(root,"species/library_blocks.tsv"))[reference=="full"]
cerebellum <- fread("22_ubiquitin/tables/date_effects.tsv")[mark=="H2AK119ubLate"]
sets <- fread(file.path(out,"peak_sets.tsv"))
key <- membership_key(class_names)
compare <- data.table(first=c("me3_only","active","flank","me3_only","quiet_deep","quiet_inter"),
                    second=c("quiet","quiet","quiet","active","me3_only","quiet_genic"))
pairing <- merge(meta[cell=="vec_wt" & mark!="input",.(wt=gsm,mark,rep)],
                 meta[cell=="vec_ko" & mark!="input",.(ko=gsm,mark,rep)],by=c("mark","rep"))
pairing[,pair:=paste0("rep",rep)]
groups <- c("me3_only","quiet","quiet_inter","quiet_genic","flank","ub_other","active","bivalent")

# 27r.1  Look for a relative shift within each IP pair ----
# A library-wide factor multiplies both class counts and cancels from
# their ratio. Input-enrichment ratios can behave differently because
# the input also varies by genomic class.
class_change <- function(wt,ko,first,second) {
  log2(ko[,first]/ko[,second])-log2(wt[,first]/wt[,second])
}
for (source_name in sets$source) {
  folder <- file.path(out,source_name)
  array <- readRDS(file.path(folder,"counts.rds"))
  effects <- fread(file.path(folder,"pair_effects.tsv"))
  stopifnot(identical(dimnames(array)$gsm,meta$gsm))
  estimates <- omissions <- uncertainty <- list()
  for (j in seq_len(nrow(pairing))) {
    current_pair <- pairing[j]
    wt <- current_pair$wt
    ko <- current_pair$ko
    for (method in c("all","unique")) for (mask_name in c("esc","lab","gaps")) {
      a <- omitted_counts(array[wt,method,mask_name,,,],key)
      b <- omitted_counts(array[ko,method,mask_name,,,],key)
      reported <- effects[wt==current_pair$wt & ko==current_pair$ko & mode==method & mask==mask_name]
      for (h in seq_len(nrow(compare))) {
        first <- compare$first[h]
        second <- compare$second[h]
        estimate <- log2(b$all[first]/b$all[second])-log2(a$all[first]/a$all[second])
        for (name in c("log2_share","log2_rx","log2_fly")) {
          terms <- reported[[name]][match(c(first,second),reported$group)]
          stopifnot(length(terms)==2L,abs(estimate-(terms[1L]-terms[2L]))<1e-12)
        }
        # Pair the same omitted chromosome or archive stratum in
        # both libraries. The 16 strata measure sampling variability.
        chrom <- class_change(a$chromosome,b$chromosome,first,second)
        strata <- class_change(a$stratum,b$stratum,first,second)
        label <- paste(j,method,mask_name,h)
        stamp <- data.table(mark=current_pair$mark,pair=current_pair$pair,mode=method,mask=mask_name,
                          contrast=paste(first,second,sep="-"))
        estimates[[label]] <- cbind(stamp,estimate,chrom_min=min(chrom),chrom_max=max(chrom),
                                     stratum_se=sampling_se(strata))
        omissions[[label]] <- cbind(stamp,unit=c(rownames(a$chromosome),paste0("block_",rownames(a$stratum))),
                                    value=as.numeric(c(chrom,strata)))
      }
      # Vary the mouse and fly observations together for the primary
      # calibration while holding each genotype's single input fixed.
      if (method=="all" && mask_name=="esc") {
        use_blocks <- function(gsm_id,counts) {
          fly <- blocks[gsm==gsm_id][order(stratum)]$fly
          signal <- counts$by_block[,"readable"]
          input <- meta[gsm==gsm_id,control_ratio]
          stopifnot(length(fly)==16L,sum(fly)==meta[gsm==gsm_id,fly_only])
          c(full=sum(signal)/sum(fly),(sum(signal)-signal)/(sum(fly)-fly))/input
        }
        log_change <- log2(use_blocks(ko,b)/use_blocks(wt,a))
        uncertainty[[j]] <- data.table(mark=current_pair$mark,pair=current_pair$pair,log2_rx_readable_blockfly=log_change[1L],
              stratum_se=sampling_se(log_change[-1L]),fly_wt=blocks[gsm==wt,sum(fly)],fly_ko=blocks[gsm==ko,sum(fly)])
      }
    }
  }
  contrasts <- rbindlist(estimates)
  print(contrasts[mode=="all" & mask=="esc" & contrast=="me3_only-quiet"])
  write_precise(contrasts,file.path(folder,"contrasts.tsv"))
  write_precise(rbindlist(omissions),file.path(folder,"omissions.tsv.gz"))
  write_precise(rbindlist(uncertainty),file.path(folder,"spike_block_se.tsv"))

  # 27r.2  Shift every adult cerebellar change by the same putative total ----
  # The ESC totals here are scenarios. They are not measured cerebellar
  # scale factors. Each cerebellar date gets equal weight.
  shift <- colMeans(cerebellum[,..groups])
  esc <- effects[mode=="all" & mask=="esc" & group=="readable" & mark=="ub"][order(pair)]$log2_rx
  scenarios <- data.table(scenario=c("constant total (cerebellar western: little change)",
                  "total chosen so Polycomb domains are unchanged",
                  "ESC rep1 calibrated total change","ESC rep2 calibrated total change"),
                 log2_total=c(0,-shift["me3_only"],esc))
  for (name in groups) scenarios[,(name):=log2_total+shift[[name]]]
  scenarios[,"me3_only-quiet":=shift["me3_only"]-shift["quiet"]]
  by_date <- cerebellum[,c("date",groups),with=FALSE]
  by_date[,"me3_only-quiet":=me3_only-quiet]
  print(scenarios[,.(log2_total,me3_only,quiet,contrast=get("me3_only-quiet"))])
  write_precise(scenarios,file.path(folder,"cerebellum_mapping.tsv"))
  write_precise(by_date,file.path(folder,"cerebellum_date_effects_used.tsv"))
}
cat("Saved independent spike-in and scale-free contrasts in",out,"\n")
