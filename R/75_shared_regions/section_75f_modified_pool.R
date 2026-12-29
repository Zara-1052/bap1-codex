# 75_shared_regions/section_75f_modified_pool.R
# Can 5hmCG increase even while its share of modified CG falls?
# Unit: a group mean across matched regions, or a single measured gene.
# Inputs: 75b R1-preferred profiles, 72a draws and 72d gene sets.
# Outputs: 75_shared_regions/tables/composition.tsv.gz, share_signs.tsv,
# share_genes.tsv.gz and balance_example.tsv
# Working directory: research/R
# Rscript 75_shared_regions/section_75f_modified_pool.R

suppressPackageStartupMessages(library(dplyr))
source("75_shared_regions/region_changes.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
profiles <- shared_profiles("r1_or_r2")
genes <- gene_panel()
bodies <- selected_genes()$primary
anchors <- element_groups(pc_elements())
groups <- c(bodies[c("long_both","long_neither","shorter_both")],
            anchors[c("pc_late","pc_early","pc_both","frank_late","frank_early","gc_late_pc_late","atac_loss")])
channels <- list(raw=c("obsWT_h","obsWT_m","obsTK_h","obsTK_m"),
          published=c("wt_h","wt_m","tk_h","tk_m"),lab=c("aC_h","aC_m","aK_h","aK_m"))
draws <- rbind(observed=rep(1,19L),pc_draws())
neutral <- 1e-6

# 1. H equals the size S of the modified pool times its H share f.
# Split the change symmetrically, using the midpoint of f for the
# S term and the midpoint of S for the f term. This identity cannot
# distinguish altered flux, cell composition or measurement changes.
decompose_h <- function(averages) {
  h0 <- averages[,1]
  h1 <- averages[,3]
  s0 <- h0+averages[,2]
  s1 <- h1+averages[,4]
  stopifnot(all(s0>0 & s1>0))
  f0 <- h0/s0
  f1 <- h1/s1
  pool <- .5*(f0+f1)*(s1-s0)
  share <- .5*(s0+s1)*(f1-f0)
  stopifnot(max(abs(pool+share-(h1-h0)))<1e-10)
  cbind(h0,h1,s0,s1,f0=f0*100,f1=f1*100,
        change_s=s1-s0,change_h=h1-h0,change_share=(f1-f0)*100,
        from_pool=pool,from_share=share)
}
six <- filter(profiles,support=="matched6")
late <- paired_windows(six,groups$pc_late)
center <- as.matrix(late$core[channels$raw])
average <- region_draws(center,late$core$chrom,draws)
components <- decompose_h(average)
print(components[1, ])
write_precise(as.data.frame(components[1, ,drop=FALSE]),file.path(common_tables,"balance_example.tsv"))

# 2. Average H and M over the regions before dividing. Draw the
# same chromosomes for all four quantities, then reconstruct the
# two contributions inside each draw. Keep paired anchors only.
sets <- split(profiles,list(profiles$control,profiles$support),drop=TRUE)
out <- list()
for (part in sets) {
  control <- part$control[1]
  support <- part$support[1]
  for (name in names(groups)) {
    regions <- paired_windows(part,groups[[name]],name %in% names(bodies))
    if (nrow(regions[[1]])<25L) next
    for (win in names(regions)) {
      x <- regions[[win]]
      if (n_distinct(x$chrom)<10L) next
      for (assay in names(channels)) {
        avg <- region_draws(as.matrix(x[channels[[assay]]]),x$chrom,draws)
        change <- decompose_h(avg)
        out[[paste(control,support,name,win,assay)]] <- data.frame(
            control,support,group=name,window=win,source=assay,n=nrow(x),region_intervals(change))
      }
    }
  }
}
composition <- bind_rows(out)
print(filter(composition,support=="matched6",group %in% c("pc_late","long_both"),
       term %in% c("change_h","from_pool","from_share")))
write_precise(composition,file.path(common_tables,"composition.tsv.gz"))

# 3. A different question concerns a typical gene. Compute its own
# ratio first. Insist on a positive denominator in every group, but
# retain negative raw H estimates explicitly. They are possible in
# these signed channel differences at very low coverage.
gene_data <- profiles %>% filter(window=="gene") %>%
  mutate(name=genes$name[id+1L],negative=obsWT_h<0 | obsTK_h<0,
    valid=obsWT_s>0 & obsTK_s>0 & (aC_h+aC_m)>0 & (aK_h+aK_m)>0,
    tko=if_else(valid,100*(obsTK_h/obsTK_s-obsWT_h/obsWT_s),NA_real_),
    bap=if_else(valid,100*(aK_h/(aK_h+aK_m)-aC_h/(aC_h+aC_m)),NA_real_)) %>%
  select(control,support,id,name,n,negative,valid,obsWT_s,obsTK_s,obsWT_h,obsTK_h,aC_m,aC_h,aK_m,aK_h,tko,bap)
print(head(filter(gene_data,!valid | negative),3))
write_precise(gene_data,file.path(common_tables,"share_genes.tsv.gz"))

# 4. Count loss of H share separately for each perturbation, then
# count genes negative in both. Leave differences within 1e-6
# percentage points of zero out of both direction counts.
signs <- list()
for (tag in c("long_both","long_neither","long","all")) {
  included <- gene_data[bodies[[tag]][gene_data$id+1L], ]
  for (depth in c(1L,25L,50L)) {
    selected <- filter(included,n>=depth)
    sample <- selected %>% group_by(control,support) %>% mutate(n_selected=n()) %>%
        filter(valid) %>% filter(n()>=25L) %>%
        summarise(group=tag,minimum=depth,n_selected=first(n_selected),n=n(),negative_estimate=sum(negative),
           median_tko=median(tko),median_bap=median(bap),n_tko_loss=sum(tko< -neutral),
           n_bap_loss=sum(bap< -neutral),n_both_loss=sum(tko< -neutral & bap< -neutral),
           n_tko_gain=sum(tko>neutral),n_bap_gain=sum(bap>neutral),
           rho=cor(tko,bap,method="spearman"),.groups="drop")
    signs[[paste(tag,depth)]] <- sample
  }
}
statistics <- bind_rows(signs)
print(filter(statistics,support=="matched6",group=="long_both"))
write_precise(statistics,file.path(common_tables,"share_signs.tsv"))
cat(nrow(composition),"component estimates and",nrow(statistics),"gene summaries in",common_tables,"\n")
