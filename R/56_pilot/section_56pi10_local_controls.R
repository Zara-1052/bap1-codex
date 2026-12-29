# 56_pilot/section_56pi10_local_controls.R
# Is the pilot coefficient exceptional among 18 nearby controls?
# Unit: a CpG with complete flanks under one pairing and normal trajectory.
# Inputs: 56pi09 neighbor words, 56h pilot, He and Li counts, 56pi04 pilot effects.
# Outputs: 56_pilot/tables/{offsets_support.tsv,offsets.tsv.gz,offset_controls.tsv,
# offset_sites.rds,offset_estimates.rds}, including all 19 omissions.
# Working directory: research/R
# Rscript 56_pilot/section_56pi10_local_controls.R

suppressPackageStartupMessages(library(dplyr))
source("56_pilot/neighbor_effects.R")
panel <- paired_panel()
codes <- readRDS(file.path(pilot_folder,"neighbor_words.rds"))
offsets <- as.integer(colnames(codes))
complete <- rowSums(codes<0)==0L
x <- neighbor_design(panel,codes)
pilot <- paired_calls("pilot")
wgbs <- paired_calls("WGBS")
li <- paired_calls("Li39")
stopifnot(ncol(x)==41L,nrow(x)==length(panel$pos))
cat(sum(!complete),"of",length(complete),"CpGs lack a flanking score\n")

# 1. Measure age in He and Dnmt3a deletion in Li at identical
# positions. Each of eight animals must have at least one observation
# per side. Pair 1 and 2 are the first and second sample at each stage.
joint <- panel$exact & minimum_count(wgbs[,,,"n"])>0 & minimum_count(li[,,,"n"])>0
he <- 100*wgbs[,,,"m"]/wgbs[,,,"n"]
cortex <- 100*per_animal(li)$rate
change <- function(rates,j) {
  gap <- rates[,,1]-rates[,,2]
  gap[,j+2]-gap[,j]
}
external <- cbind(He1=change(he,1),He2=change(he,2),Li1=change(cortex,1),Li2=change(cortex,2))
i <- which(joint & complete & panel_mask(panel,"gain","11"))
print(head(data.frame(pos=panel$pos[i],external[i,],x[i,c("A","A-21","A21")])))

# 2. Use a separate model for each shift. Save the positions once
# per common support, including the number lost to incomplete flanks.
observations <- estimates <- indices <- list()
for (screen in age_screens) for (group in c("gain","loss")) {
  eligible <- panel_mask(panel,group,screen) & joint
  i <- which(eligible & complete)
  models <- fit_neighbors(x[i,],external[i,],panel$chrom[i],offsets)
  for (k in colnames(external)) {
    source <- substr(k,1,2)
    pair <- as.integer(substr(k,3,3))
    name <- paste(source,pair,group,screen)
    observations[[name]] <- data.frame(source,pair,group,screen,n=sum(eligible),complete=length(i))
    indices[[name]] <- i
    estimates[[name]] <- models[,,,k]
  }
  cat(screen,group,length(i),"shared He and Li positions\n")
}

# 3. Apply the same sequence checks to separately covered animals
# and common sides in the Bap1 pilot. Each screen takes only the pair
# omitted from the adult selection. Subtract before averaging.
for (pair in 1:2) {
  measurements <- neighbor_pilot(pilot,panel,pair)
  for (screen in pair_screens(pair)) for (group in c("gain","loss")) {
    for (m in measurements) {
      eligible <- panel_mask(panel,group,screen) & m$keep
      i <- which(eligible & complete)
      models <- fit_neighbors(x[i,],m$values[i,,drop=FALSE],panel$chrom[i],offsets)
      for (source in colnames(m$values)) {
        name <- paste(source,pair,group,screen)
        observations[[name]] <- data.frame(source,pair,group,screen,n=sum(eligible),complete=length(i))
        indices[[name]] <- i
        estimates[[name]] <- models[,,,source]
      }
    }
    name <- function(source) paste(source,pair,group,screen)
    estimates[[name("pilot")]] <- estimates[[name("mutant")]]-estimates[[name("control")]]
  }
  cat("Fitted pilot pair",pair,"\n")
}
write_precise(bind_rows(observations),file.path(pilot_folder,"offsets_support.tsv"))
saveRDS(indices,file.path(pilot_folder,"offset_sites.rds"))

# 4. Contrast gain and loss, then compare the mean central coefficient
# against the mean of the 18 shifted estimates on matched omissions.
for (key in grep(" gain ",names(estimates),value=TRUE)) {
  estimates[[sub(" gain "," gain_minus_loss ",key)]] <- estimates[[key]]-estimates[[sub(" gain "," loss ",key)]]
}
labels <- strsplit(names(estimates)," ",fixed=TRUE)
catalog <- as.data.frame(do.call(rbind,labels))
names(catalog) <- c("source","pair","group","screen")
rows <- comparisons <- average <- list()
for (source in sort(unique(catalog$source),method="radix")) for (group in c("gain","loss","gain_minus_loss")) {
  for (pair in c("1","2","both")) {
    use <- catalog$source==source & catalog$group==group & (catalog$pair==pair | pair=="both")
    selected <- estimates[use]
    n_screens <- if (source %in% c("He","Li")) 4L else 2L
    stopifnot(length(selected)==n_screens*(1L+(pair=="both")))
    result <- summarize_neighbors(selected[order(names(selected),method="radix")],offsets)
    id <- length(average)+1L
    rows[[id]] <- data.frame(source,pair,group,index=id-1L,result$details)
    comparisons[[id]] <- data.frame(source,pair,group,result$comparison)
    average[[id]] <- result$average
  }
}
models <- bind_rows(rows)
controls <- bind_rows(comparisons)
print(filter(controls,group=="gain",pair=="both"))
if (all(complete)) {
  reference <- read.delim(file.path(pilot_folder,"pilot_effects.tsv.gz"))
  primary <- filter(reference,group=="gain",mode=="both_strands",metric=="A",
                    result=="mutant_minus_control",response=="pilot")
  control <- filter(models,group=="gain",source=="pilot",pair=="both",offset==21)
  stopifnot(nrow(control)==1L,nrow(primary)==1L,abs(control$A-primary$value)<1e-7)
}
write_precise(models,file.path(pilot_folder,"offsets.tsv.gz"))
write_precise(controls,file.path(pilot_folder,"offset_controls.tsv"))
saveRDS(list(estimates=estimates,average=average),file.path(pilot_folder,"offset_estimates.rds"))
cat(nrow(models),"offset fits and intervals saved in",pilot_folder,"\n")
