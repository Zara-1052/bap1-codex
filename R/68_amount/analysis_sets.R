# 68_amount/analysis_sets.R
# Link site filters and sample panels to questions about missing calls
# and sequence choice. The dyad and strand comparisons use the same sites.
source("68_amount/amount_components.R")
stages <- list(core=c("primary","positive"),laboratory=c("lab_full","visible"),
    support=c("min1","min10","mod5","full_context","full_tile","lower_gc"),
    specificity=c("shifted","site_weights","no_extra","limit_free","geometric","palindrome","uninverted"))
main_groups <- c("all","stable",tail_groups)
key_groups <- c("all","stable","gain","loss","gain_both","gain_ac_loss","loss_ac_loss")
moment_path <- function(stage,chr) file.path("68_amount/moments",stage,paste0(chr,".rds"))
# Enforce library depth on every strand, then check the modified
# denominator on both strands of the pooled runs for each mouse.
eligible_cpgs <- function(d,version,profile) {
  good <- d$minimum>=5L
  pass <- switch(version,
    lab_full=rep(TRUE,length(good)),
    visible=d$visible,
    min1=d$minimum>0,
    min10=d$minimum>=10,
    positive=good & d$modified>0,
    mod5=good & d$modified>=5,
    no_extra=good & profile$profiles["primary",d$words+1L,"extra_cg"]<0,
    full_context=good & d$full,
    full_tile=tabulate(d$region[!good],length(d$start))[d$region]==0,
    lower_gc=good & d$gc[d$region]<=350,
    limit_free=good & !profile$risk[d$words+1L],
    uninverted=good & !d$inverted,
    palindrome=good & d$words==profile$complement[d$words+1L],
    primary=,shifted=,site_weights=,geometric=good,
    stop("Unknown definition ",version))
  usable_sites(d$region,pass)
}
# One named technical run or one mouse, in both cases splitting by
# mm10 strand. Each mouse's two libraries contribute their actual depths.
observed_strands <- function(raw,idx,sample) {
  libs <- if (sample %in% mouse_ids) {
    if (sample=="CBM2") 1:2 else 3:4
  } else match(sample,tech_ids)
  counts <- raw[idx,libs[1],,]
  if (length(libs)==2L) counts <- counts+raw[idx,libs[2],,]
  list(plus=strand_rates(counts[,1,]),minus=strand_rates(counts[,2,]))
}

# At a named set of sites, calculate between-dyad effects inside a tile
# and, where measured, plus-minus effects at the very same dyad.
one_population <- function(d,idx,key,version,profile) {
  site_weights <- version=="site_weights"
  share <- version %in% c("positive","mod5")
  code <- if (version=="shifted") d$shift[idx] else d$words[idx]
  region <- d$region[idx]
  x <- sequence_matrix(profile,code,"dyad",version)
  between <- local_design(x,region,"dyad",site_weights)
  both <- !version %in% c("lab_full","visible","palindrome","geometric")
  if (both) {
    x_strand <- sequence_matrix(profile,code,"strand")
    within <- local_design(x_strand,region,"strand",site_weights)
  }
  samples <- if (version=="primary") c(mouse_ids,tech_ids,lab_ids) else
    if (version %in% stages$laboratory) lab_ids else mouse_ids
  evaluation <- held_pools(key)
  rows <- products <- list()
  for (sample in samples) {
    if (sample %in% lab_ids) {
      pools <- evaluation[match(sample,lab_ids),]
      levels <- laboratory_rates(d$lab,idx,pools)
    } else {
      strands <- observed_strands(d$raw,idx,sample)
      levels <- (strands$plus+strands$minus)/2
    }
    components <- dyad_parts(between,levels)
    rows[[length(rows)+1L]] <- data.frame(kind="dyad",sample)
    products[[length(products)+1L]] <- amount_terms(between,components,share)
    if (both && !sample %in% lab_ids) {
      difference <- strand_parts(within,strands$plus,strands$minus)
      rows[[length(rows)+1L]] <- data.frame(kind="strand",sample)
      products[[length(products)+1L]] <- amount_terms(within,difference,share)
    }
  }
  list(meta=data.frame(dplyr::bind_rows(rows),dyads=length(idx),tiles=length(between$n)),
       products=products)
}
# Repeat over the named screens. Full lab support and visibility use the
# age groups. More expensive sensitivities use just the seven key groups.
chromosome_models <- function(chr,d,version,profile) {
  pass <- eligible_cpgs(d,version,profile)
  sets <- nano_screens
  if (!version %in% stages$core) {
    keep <- if (version %in% stages$laboratory) main_groups else key_groups
    sets <- sets[sets$group %in% keep,]
  }
  meta <- products <- list()
  for (i in seq_len(nrow(sets))) {
    idx <- which(pass & d$masks[d$region,sets$mask[i]])
    if (!length(idx)) next
    group <- sets$group[i]
    key <- sets$split[i]
    model <- one_population(d,idx,key,version,profile)
    meta[[i]] <- data.frame(chrom=chr,version,group,split=key,model$meta)
    products <- c(products,model$products)
  }
  cat(chr,version,length(products),"sets of cross-products\n")
  list(meta=dplyr::bind_rows(meta),products=products)
}
