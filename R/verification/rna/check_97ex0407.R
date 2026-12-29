# verification/rna/check_97ex0407.R
# Rscript verification/rna/check_97ex0407.R from research/R in mariner_env
# Exact window and pool identities, orientations, masks, counts, signs
# and exported weights. For text exports preserve the precision of the
# earlier tests. 11/12/8 significant places allow 5.02e-11/5.1e-12/5.01e-8
# relative error. Mean reductions allow 2e-11 points or 1e-10 for 82f
# and the 79g regression. The older plotted levels used an 11-digit
# intermediate. Use 88m's 2e-9 limit on those recombined values.
suppressPackageStartupMessages(library(dplyr))
source("verification/core/compare.R")
source("shared/formats.R")
data.table::setDTthreads(1L)
out <- "97_explanations/tables"
m <- "../reviews/synthesis_maturation/results"
d <- "../investigations/discordance/results"
read <- function(f) read.delim(file.path(out,paste0(f,".tsv")))
readz <- function(f) read.delim(file.path(out,paste0(f,".tsv.gz")))
disc <- function(f) read.delim(file.path(d,f))
ref <- function(f) read.delim(file.path(m,f))
tests <- list()

# 1. Check every weight of each match. A genomic window recurs in
# other assignments, but only once per assignment and population.
old <- "../investigations/regulatory_dna/results"
main <- read_parquet(file.path(old,"gain_quadratic_main_weights.parquet"))
cal <- function(x) filter(x,(mode=="core" & model=="calibrated") | (mode=="common" & model=="full"))
normal <- cal(main) %>% transmute(population=ifelse(mode=="core","calibrated","additional"),
    assignment=paste0("w",early,adult,test_sex),arm=ifelse(case,"KR","Ac"),site,weight)
read_only <- read_parquet("../investigations/masking/results/rematch_ub_6_windows.parquet") %>%
    filter(scenario=="read_only") %>% transmute(population="read_only",assignment=paste0("w",early,adult,test_sex),
       arm,site,weight)
w <- readz("window_weights")
key <- c("population","assignment","arm")
tests$members <- compare_tables(w[names(normal)],bind_rows(normal,read_only),"window weights",c(key,"site"))
q <- read.delim(file.path(old,"gain_quadratic_main_assignments.tsv.gz"))
original <- cal(q) %>% filter(arm!="difference") %>%
   transmute(population=ifelse(mode=="core","calibrated","additional"),
      assignment=paste0("w",early,adult,test_sex),arm=ifelse(arm=="case","KR","Ac"),
      P12_control=total_P12_ctrl,P12_mutant=total_P12_mut,adult_control=total_adult_ctrl,
      adult_mutant=total_adult_mut,P12=total_P12,adult=total_adult)
new <- read("window_levels")
x <- subset(new,population!="read_only")[names(original)]
tests$assigned <- compare_tables(x,original,"normal and extended windows",key,setdiff(names(x),key),2e-11,5.02e-11)
older <- read.delim("../investigations/masking/results/rematch_ub_6_assignments.tsv.gz") %>%
  filter(scenario=="read_only",arm!="difference") %>%
  transmute(assignment=paste0("w",early,adult,test_sex),arm,windows=n,P12_control=total_P12_ctrl,
            adult_control=total_adult_ctrl,P12=total_P12,adult=total_adult,ub_log2=lab_logFC)
tests$reads <- compare_tables(subset(new,population=="read_only")[names(older)],older,
     "six-pair H2AK119ub match",c("assignment","arm"),names(older)[4:8],2e-11,5.02e-11)
prior <- read.delim("../reviews/audit_primary/assignments.tsv") %>%
  filter(mode %in% c("core","common"),label=="all") %>%
  transmute(population=ifelse(mode=="core","calibrated","additional"),arm,
    assignment=paste0("w",screen,substr(pair,1,1)),pair,sites,windows,original_windows,mass,
    T_d_mean,T_d_slope,EM_d_mean,EM_d_slope)
tests$strands <- compare_tables(read("window_strands")[names(prior)],prior,"common dyad effects",
     key,names(prior)[8:12],1e-10,5.1e-12)

# 2. Trace all raw-U assignments through both exclusions, compare
# the complete profiles and independently recombine the intervening set
# from the first study's CpG values and the later window weights.
weights <- read_parquet(file.path(d,"weights.parquet")) %>% filter(comparison=="raw_U") %>%
   transmute(row,arm=group,assignment,weight)
support <- read_parquet(file.path(d,"support.parquet"))
held <- read_parquet(file.path(m,"figure_weights.parquet"))
s <- readz("spatial_support")
old_support <- weights %>% left_join(support[c("row","windows")],by="row") %>%
     mutate(spatial=windows,external=row %in% held$row) %>% dplyr::select(-windows)
tests$support <- compare_tables(s[names(old_support)],old_support,"spatial masks",c("row","assignment"))
key <- c("arm","assignment","band")
tests$held <- compare_tables(filter(s,external)[c("row","arm","assignment","weight")],
             held[c("row","arm","assignment","weight")],"common windows",c("row","assignment"))
a <- read("spatial_assignments")
spatial <- disc("matched_assignments.tsv.gz") %>% filter(mask=="windows",comparison=="raw_U") %>%
   transmute(arm=group,assignment,band=zone,windows=n,mass,P12_C=P12_T_c,P12_M=P12_T_m,
             adult_C=adult_T_c,adult_M=adult_T_m,P12=P12_T,adult=adult_T)
tests$spatial <- compare_tables(filter(a,population=="spatial")[names(spatial)],spatial,
    "all supported windows",key,names(spatial)[5:11],2e-11)
common <- ref("extended_levels.tsv") %>% rename(windows=n,mass=raw_mass)
tests$external <- compare_tables(filter(a,population=="common")[names(common)],common,
    "shared DNA levels",key,setdiff(names(common),c(key,"windows")),2e-11,5.02e-11)
ub <- ref("extended_ub.tsv") %>% transmute(arm,assignment,windows=n,mass,ub_log2=ub)
tests$ub <- compare_tables(filter(a,population=="common",band=="core")[names(ub)],ub,
    "common H2AK119ub",key[1:2],c("mass","ub_log2"),2e-11,5.02e-11)
context <- disc("context_frozen.tsv") %>% filter(comparison=="raw_U",
    field %in% c("Ub_size","center1k_adult_ub_D","center1k_adult_atac_D")) %>%
    transmute(assignment,arm=group,field=ifelse(field=="Ub_size","ub_log2",field),value)
signal <- tidyr::pivot_longer(read("spatial_ub"),-c(arm,assignment),names_to="field",values_to="value")
tests$context <- compare_tables(signal,context,"central signal scales",c("assignment","arm","field"),"value",2e-11)
positions <- readz("spatial_positions")
bands <- unique(positions$band)
wanted <- read_parquet(file.path(m,"figure_windows.parquet"),columns=c("row","band","n","chrom","start","end"))
wanted <- rename(wanted,common=n)
tests$positions <- compare_tables(filter(positions,!is.na(common))[names(wanted)],wanted,
                  "common band support",c("row","band"))
ids <- ref("figure_ids.tsv")
middle <- list()
for (band_name in bands) {
  dna <- read_parquet(file.path(d,paste0("dna_",band_name,".parquet")))
  covered <- subset(positions,band==band_name)
  stopifnot(setequal(covered$row,old_support$row[old_support$spatial]),
            !anyDuplicated(covered$row),all(covered$n==dna$nCG[match(covered$row,dna$row)]))
  if (band_name %in% wanted$band) for (j in seq_len(nrow(ids))) {
    k <- ids$assignment[j]
    columns <- as.character(ids[j,-1])
    for (group in c("KR","Ac")) {
      z <- subset(held,arm==group & assignment==k)
      at <- match(z$row,dna$row)
      means <- as.vector(crossprod(z$applied,as.matrix(dna[at,columns])))
      names(means) <- names(ids)[-1]
      middle[[length(middle)+1L]] <- data.frame(assignment=k,arm=group,band=band_name,dyads=sum(dna$nCG[at]),as.list(means))
    }
  }
}
middle <- bind_rows(middle)
tests$middle <- compare_tables(filter(a,population=="surviving")[names(middle)],middle,
                   "retained windows original dyads",key,names(ids)[-1],2e-11)

# 3. Individual external profiles include four He mice. The display
# uses two ages and the original control profiles in its D range.
gap <- read("profile_averages")
before <- ref("figure_samples.tsv")
same <- before %>% mutate(profile=ifelse(grepl("^weeks",profile),pool,profile)) %>%
   group_by(profile) %>% summarise(across(c(KR,Ac,core,outer,D),mean),.groups="drop")
tests$gap <- compare_tables(gap[names(same)],same,"profile differences","profile",
      names(same)[-1],2e-9,5.02e-11)
contrast <- read("profile_contrast")
old <- ref("extended_bounds.tsv")
measure <- data.frame(profile=c("adult_effect","maximum_exchange","excess"),
                      mean=c(contrast$observed,contrast$allowed,contrast$excess))
tests$range <- compare_tables(measure,old[old$profile %in% measure$profile,names(measure)],
       "mixture bound","profile","mean",2e-11,5.02e-11)
stopifnot(contrast$profiles==7,contrast$sources==3,
          abs(contrast$max_external-max(abs(same$core[!same$profile %in% c("adult_C","adult_M","P12_C","P12_M")])))<2e-9)

# 4. Test every selected accessible peak, its matched weights and
# contrasts from all four physical pairs as well as the printed output.
screen <- readz("peak_selection")
prior <- read_parquet(file.path(d,"balance_w.parquet"))
prior <- filter(prior,mask=="main",spec=="group",model=="control")
rotations <- disc("rotations.tsv")
x <- filter(screen,main,group!="outside")
y <- distinct(mutate(prior,split=rotations$split[rot+1L]),split,row,group)
tests$selection <- compare_tables(x[names(y)],y,"selected peak IDs",c("split","row"))
used <- readRDS("82_spatial_matches/fits/main_group/w.rds") %>% filter(model=="control")
tests$weights <- compare_tables(used,prior,"peak weights",c("rot","fold","row","group"))
values <- read("peak_contrasts")
paired <- tidyr::pivot_longer(read("peak_pairs"),-c(band,pair,rotations),names_to="comparison",values_to="value") %>%
     dplyr::select(-rotations) %>% tidyr::pivot_wider(names_from=pair,values_from=value)
result <- tidyr::pivot_longer(values,-band,names_to="comparison",values_to="effect") %>%
  left_join(paired,by=c("comparison","band"))
replay <- read_parquet("verification/external/iterations/82/outcomes/effects.parquet")
for (version in c("binary","printed")) {
  old <- if (version=="binary") replay else disc("effects.tsv.gz")
  earlier <- old %>% filter(mask=="main",spec=="group",model=="control",outcome=="adult_T",
        comparison %in% result$comparison,zone %in% result$band) %>% rename(band=zone)
  tests[[version]] <- compare_tables(result,earlier[names(result)],paste("four peak groups",version),
      c("band","comparison"),names(result)[3:7],1e-10,if (version=="binary") 0 else 5.01e-8)
  index <- match(paste(result$band,result$comparison),paste(earlier$band,earlier$comparison))
  stopifnot(all(sign(result$effect)==sign(earlier$effect[index])))
}
save_comparison(bind_rows(tests),"verification/rna/97ex0407.tsv")
