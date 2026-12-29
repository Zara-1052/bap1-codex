# 56_direction/section_56i_matched_dyads.R
# Do normal gains and losses have different gaps after matching sequence and a separate animal?
# Unit: one covered CpG within a mouse, control screen, preference class and matching cell.
# Inputs: 56h strand counts, lab references and masks, 53d biochemical profiles.
# Outputs: 56_direction/tables/strand_*_omissions.tsv.gz and matches/*.rds with exact selections.
# Working directory: research/R
# Rscript 56_direction/section_56i_matched_dyads.R

suppressPackageStartupMessages(library(dplyr))
source("56_direction/matched_strands.R")
stages <- strsplit(Sys.getenv("BAP1_PAIR_STAGES","pilot,nano,WGBS,TAB"),",",fixed=TRUE)[[1]]
workers <- as.integer(Sys.getenv("BAP1_WORKERS","3"))
out <- file.path(direction_tables,"matches")
dir.create(out,showWarnings=FALSE)
panel <- paired_panel()
profiles <- orientation_scores(0:4095)
classes <- sequence_groups(panel)
he <- he_reference(panel)
nanopore <- paired_calls("nano")
nano <- nano_reference(nanopore)
average_nano <- cbind(T=rowMeans(nano$T),H=rowMeans(nano$H))
lab <- cbind(T=rowMeans(panel$lab[,9:12,"T"]),H=rowMeans(panel$lab[,9:12,"H"]))

# 1. Begin with CBM2. The preferred side has a higher A score and an
# oxidation score at least half a standard deviation higher. Use CBM3
# for the two 10-point bins. Match the written word before comparing gaps.
first <- paired_observations(panel,"nano",nanopore,1L,he,nano)
test <- classes$both
gain <- panel_mask(panel,"gain","11")
loss <- panel_mask(panel,"loss","11")
i <- which(test$keep & first$ok & (gain | loss))
example <- direction_observations(i,first,test,profiles,panel)
cells <- matched_cells(example,"other10",panel,average_nano,lab)
print(head(data.frame(site=i,word=example$word,key=cells$key,loss=loss[i],example$y)))
support <- table(cells$key,loss[i])
k <- rownames(support)[which(rowSums(support>0)==2)[1]]
print(head(data.frame(word=example$word,loss=loss[i],example$y)[as.character(cells$key)==k,]))
estimate <- summarize_matched_cells(example$y,panel$chrom[i],cells$key,loss[i],TRUE)
print(subset(estimate,omit==0,select=c(arm,eligible,in_matched,mass,effective,gap,reference_T,reference_H)))

# 2. Score an individual mouse. Membership for each control screen
# can change even when the measurements and reference levels are fixed.
# Preserve the test sites, assignments and references before averaging.
compare_animal <- function(mouse,stage,calls) {
  chosen <- paired_observations(panel,stage,calls,mouse,he,nano)
  masks <- lapply(chosen$screens,function(s) list(gain=panel_mask(panel,"gain",s),loss=panel_mask(panel,"loss",s)))
  names(masks) <- chosen$screens
  selected <- Reduce("|",lapply(masks,function(s) s$gain | s$loss))
  procedures <- switch(stage,pilot=c("raw","motif","other10"),nano=c("raw","motif","other10","other5"),
                       strand_modes)
  records <- list()
  for (class_name in names(classes)) {
    rule <- classes[[class_name]]
    rows <- which(chosen$ok & selected & rule$keep)
    if (!length(rows)) next
    d <- direction_observations(rows,chosen,rule,profiles,panel)
    keys <- list()
    for (procedure in procedures) {
      if (!class_name %in% c("both","opposed") && !procedure %in% c("raw","motif","other10")) next
      cells <- matched_cells(d,procedure,panel,average_nano,lab)
      keys[[procedure]] <- cells
      for (screen in chosen$screens) {
        arms <- masks[[screen]]
        stopifnot(!any(arms$gain & arms$loss))
        take <- which(cells$use & (arms$gain[rows] | arms$loss[rows]))
        matched <- summarize_matched_cells(d$y[take,,drop=FALSE],panel$chrom[rows[take]],
                    cells$key[take],arms$loss[rows[take]],procedure!="raw")
        if (is.null(matched)) next
        records[[length(records)+1L]] <- data.frame(stage,age=chosen$age,animal=chosen$name,screen,
                                     procedure,class_name,matched,row.names=NULL)
      }
    }
    # The same scored rows are referenced by many thresholds. Store
    # the decision for each method once and reapply the regional masks.
    saveRDS(list(sites=rows,flip=d$flip,methods=keys,more=d$y[,"more"]==1,less=d$y[,"less"]==1,
                 screens=chosen$screens,age=chosen$age),
            file.path(out,paste0(stage,"_",chosen$name,"_",class_name,".rds")))
    cat(stage,chosen$name,class_name,length(rows),"candidate dyads\n")
  }
  bind_rows(records)
}
# 3. Count the two arms after each deletion. Under exact matching the
# fractions of the two reference orientations agree by construction.
# Reference-free estimates use every eligible site with unit weight.
for (stage in stages) {
  calls <- if (stage=="nano") nanopore else paired_calls(stage)
  n <- if (stage=="nano") 2L else 4L
  fits <- parallel::mclapply(seq_len(n),compare_animal,stage=stage,calls=calls,mc.cores=min(n,workers))
  bad <- which(!vapply(fits,is.data.frame,TRUE))
  if (length(bad)) stop(stage," animal ",bad[1]," ",fits[[bad[1]]])
  results <- bind_rows(fits)
  stopifnot(!anyDuplicated(results[c("stage","age","animal","screen","procedure","class_name","arm","omit")]))
  path <- file.path(direction_tables,paste0("strand_",stage,"_omissions.tsv.gz"))
  print(table(results$animal,results$procedure))
  write_precise(results,path)
  cat(nrow(results),"arm estimates and omissions saved to",path,"\n")
}
