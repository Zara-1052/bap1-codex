# 57_alternatives/section_57x08_internal_controls.R
# If the apparent gap reflects poor protection of modified DNA, does it recur in high-5mCG controls?
# Unit: a single CpG in a forward reference 8-mer stratum and one adult pair.
# Inputs: 57a, c, f, g, 45a sample labels and 53d sequence scores.
# Outputs: 57_alternatives/tables/plasmid_{contexts,overlap}.tsv, controls.tsv,
# controls_screens.tsv.gz, control_words.rds and controls_omissions.rds.
# Working directory: research/R
# Rscript 57_alternatives/section_57x08_internal_controls.R

suppressPackageStartupMessages(library(dplyr))
source("57_alternatives/word_controls.R")
em <- em_panel()
panel <- em$panel
x <- readRDS(file.path(em_tables,"design.rds"))
registry <- readRDS(file.path(em_tables,"reference_P39.rds"))
samples <- read.delim("45_acquisition/tables/libraries.tsv")
export <- read.delim(file.path(em_tables,"export.tsv"))
plasmid <- read.delim(file.path(em_tables,"plasmid_data.tsv.gz"))
masks <- read.delim(file.path(em_tables,"plasmid_mask.tsv"))
scores <- read_preferences()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. Measure how many genomic sites have their actual word on the
# plasmid after removing dyads within ten bases of the anomaly.
positions <- filter(masks,pad==10,keep) %>% select(base0,word=observed,code)
assays <- filter(plasmid,pad==10)
stopifnot(nrow(positions)==163L,all(table(assays$base0)==8L))
positions$reverse_code <- scores$complement[positions$code+1L]
context <- inner_join(positions,distinct(assays,base0,A,TM),by="base0",relationship="one-to-one")
stopifnot(nrow(context)==163,max(abs(orientation_scores(context$code)[,"A"]-context$A))<1e-8)
overlap <- bind_rows(lapply(age_screens,function(screen) {
  gain <- screen_sites(panel,screen)$gain & em$min_depth>=3
  bind_rows(lapply(c("all","strong_A"),function(group) {
    selected <- if (group=="all") gain else gain & abs(x[,"A"])>=2
    a <- x[selected,"A"]
    word <- panel$code[selected]
    data.frame(screen,group,eligible=sum(selected),sd=sqrt(mean((a-mean(a))^2)),
      exact=sum(word %in% context$code),either_orientation=sum(word %in% c(context$code,context$reverse_code)))
  }))
}))
print(overlap)
write_precise(context,file.path(review_folder,"plasmid_contexts.tsv"))
write_precise(overlap,file.path(review_folder,"plasmid_overlap.tsv"))

# 2. Recover the donor pairing before looking at classified evoC reads.
# This control pools counts across sexes before dividing. The measured
# EM comparisons still use separate sex-specific pairs.
ids <- export$evoC[match(em$samples,export$sample)]
ordered <- samples[match(ids,samples$sample_id),]
print(ordered)
stopifnot(all(ordered$offset==c(10,11,8,9,14,15,12,13)),all(ordered$stage=="adult"),
     all(ordered$condition==rep(c("control","mutant"),each=4)),all(ordered$batch==rep(1:2,4)),
     all(ordered$sex==rep(c("male","male","female","female"),2)),
     all(registry$pos==panel$pos0),all(registry$chrom==match(panel$chrom,autosomes)))
counts <- registry$evo[,ordered$offset+1L,]
n <- counts[,,3]+counts[,,4]
stopifnot(all(n>0),all(counts[,,3]>=counts[,,1]+counts[,,2]))
ex <- screen_sites(panel,"12")
groups <- control_subsets("12",ex,counts,n)
print(vapply(groups,sum,0))
classes <- orient_dyads(x)[c("strong","aligned","opposed")]
names(classes)[1] <- "strong_A"

# 3. Keep a common word distribution, including the strand in which
# it was written. Losing a word on either side changes the support
# for both sides. Each omitted chromosome can change these weights.
match_pair <- function(id) {
  a <- assignments[id,]
  masks <- screen_sites(panel,a$screen)
  controls <- control_subsets(a$screen,masks,counts,n)
  records <- estimates <- selected <- list()
  for (reference in names(controls)) {
    other <- controls[[reference]]
    stopifnot(!any(masks$gain & other))
    for (population in names(classes)) {
      if (population!="strong_A" && !reference %in% c("stable","high_M80")) next
      test <- classes[[population]]
      i <- which(test$keep & em$min_depth>=3L & (masks$gain | other))
      direction <- test$sign[i]
      v <- strand_pairs(em,a$pair,i,direction)
      gap <- v$high-v$low
      mean <- (v$high+v$low)/2
      j <- c(a$j,a$j+4L)
      M <- 100*counts[i,j,1]/n[i,j]
      H <- 100*counts[i,j,2]/n[i,j]
      y <- cbind(gap_C=gap[,1],gap_M=gap[,2],change=gap[,2]-gap[,1],
        mean_C=mean[,1],mean_M=mean[,2],depth_shift=v$depth[,2]-v$depth[,1],
        evo_M_C=M[,1],evo_M_M=M[,2],evo_H_C=H[,1],evo_H_M=H[,2],A=abs(x[i,"A"]),TET=x[i,"TM"]*direction)
      result <- matched_words(panel$code[i],other[i],registry$chrom[i],y)
      key <- data.frame(population,reference,pair=a$pair,screen=a$screen)
      selected[[length(selected)+1L]] <- list(key=key,i=i,reference=other[i],
              direction=direction,weights=result$weights)
      for (arm in names(result$values)) {
        value <- result$values[[arm]]
        estimates[[length(estimates)+1L]] <- value
        records[[length(records)+1L]] <- data.frame(key,arm,result$support,t(value[1,]),row.names=NULL)
      }
    }
  }
  cat(id,length(selected),"matched comparisons\n")
  list(selected=selected,results=estimates,records=bind_rows(records))
}
fits <- parallel::mclapply(rownames(assignments),match_pair,mc.cores=workers)
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) stop(fits[[bad[1]]])
members <- do.call(c,lapply(fits,"[[","selected"))
screens <- bind_rows(lapply(fits,"[[","records"))
values <- do.call(c,lapply(fits,"[[","results"))
keys <- c("population","reference","arm","pair","screen")
summary <- combine_assignments(screens[keys],values)
print(subset(summary,population=="strong_A" & reference=="high_M80" & metric %in% c("gap_C","gap_M","change")))
write_precise(summary,file.path(review_folder,"controls.tsv"))
write_precise(screens,file.path(review_folder,"controls_screens.tsv.gz"))
saveRDS(members,file.path(review_folder,"control_words.rds"))
saveRDS(values,file.path(review_folder,"controls_omissions.rds"))
cat(nrow(summary),"control quantities saved in",review_folder,"\n")
