# 25_assays/section_25t_release_changes.R
# What changed when the earlier TLEN restriction and control reuse were fixed?
# Unit: a matched release row for a library, region class, split or decile.
# Inputs: 22f–i complete and historical temporal and compartment tables.
# Outputs: tables/revisions/ paired comparisons on their original keys,
# plus full precision diagnostics used in 25u.
# Working directory: research/R
# Rscript 25_assays/section_25t_release_changes.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "25_assays/tables/revisions"
dir.create(out,showWarnings=FALSE)
root <- "22_ubiquitin/tables"
old <- file.path(root,"historical/temporal")
now <- file.path(root,"temporal")
old_comp <- file.path(root,"historical/compartment")
comp <- file.path(root,"compartment")
key <- fread(file.path(root,"library_key.tsv"))
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")

# 25t.1  Establish the same library and site rows before measuring changes ----
# The old and new analyses used the same path for different fragment
# releases. Counts in 22g were reconstructed explicitly for each version.
paired <- function(a,b,by) {
  if (anyDuplicated(a,by=by) || anyDuplicated(b,by=by) || nrow(a[!b,on=by]) || nrow(b[!a,on=by])) {
    print(head(a[!b,on=by]))
    print(head(b[!a,on=by]))
    stop("Check release identifiers")
  }
  merge(a,b,by=by,suffixes=c("_old","_new"))
}
libraries <- paired(fread(file.path(old,"libraries.tsv")),fread(file.path(now,"libraries.tsv")),
                    c("name","mark","age","genotype","date"))
libraries[,path_old:=ifelse(age=="adult",
        file.path(work,"retained/fragments",paste0(key$srr[match(name,key$name)],".parquet")),
        file.path(work,"retained/opus/fragments",paste0(name,".parquet")))]
libraries[,path_new:=path_old]
libraries[,ratio_readable:=readable_total_old/readable_total_new]
print(libraries[,.(n=.N,min=min(ratio_readable),max=max(ratio_readable)),by=age])
write_precise(libraries,file.path(out,"libraries_compare.tsv"))
a <- fread(file.path(old,"peak_counts.tsv.gz"))
b <- fread(file.path(now,"peak_counts.tsv.gz"))
adult <- libraries[age=="adult",name]
early <- libraries[age=="P12",name]
stopifnot(all(libraries[age=="adult",ratio_readable]==1),identical(a$id,b$id),all(a[,..adult]==b[,..adult]))
print(range(colSums(a[,..early])/colSums(b[,..early])))
a <- fread(file.path(old,"element_effects.tsv.gz"))
b <- fread(file.path(now,"element_effects.tsv.gz"))
adult_only <- c("adult_ub","adult_ac","ctrl_adult_ub_cpm","ctrl_adult_ac_cpm","base_ok")
stopifnot(identical(a$id,b$id),all(a[,..adult_only]==b[,..adult_only]))
eligible <- b$base_ok
columns <- c("p12_ub","p12_ac","ctrl_dev_ub","ctrl_dev_ac")
element <- rbindlist(lapply(columns,function(k) {
  x <- a[[k]][eligible]
  y <- b[[k]][eligible]
  data.table(column=k,pearson_r_old_new_base_ok=cor(x,y),mean_old=mean(x),mean_new=mean(y))
}))
write_precise(element,file.path(out,"element_effects_compare.tsv"))

# 25t.2  Trace the 36 adult splits and within-date changes ----
# P12 recovery should affect the response only. Selecting different
# controls for normal development also changes the estimated adult term.
g <- paired(fread(file.path(old,"heldout_groups.tsv")),fread(file.path(now,"heldout_groups.tsv")),
            c("ub_sel","ac_sel","group"))
stopifnot(all(g$n_old==g$n_new),identical(g$adult_ub_heldout_old,g$adult_ub_heldout_new),
          identical(g$adult_ac_heldout_old,g$adult_ac_heldout_new))
s <- paired(fread(file.path(old,"heldout_summary.tsv")),fread(file.path(now,"heldout_summary.tsv")),
            c("group","quantity"))
for (k in c("mean","min","max")) s[,(paste0(k,"_change")):=get(paste0(k,"_new"))-get(paste0(k,"_old"))]
date <- paired(fread(file.path(old,"effects_by_date.tsv")),fread(file.path(now,"effects_by_date.tsv")),
               c("mark","age","date","group"))
date[,change:=effect_new-effect_old]
stopifnot(all(date[age=="adult",change]==0),all(date[age=="adult",n_new==n_old]))
print(date[age=="P12",.(max_abs=max(abs(change)),sign_changes=sum(sign(effect_new)!=sign(effect_old)))])
write_precise(g,file.path(out,"heldout_groups_compare.tsv"))
write_precise(s,file.path(out,"heldout_summary_compare.tsv"))
write_precise(date,file.path(out,"effects_by_date_compare.tsv"))

# 25t.3  Compare the revised acetylation stratifier to the plotted curve ----
# The old file contained two identically named stratifier_new columns.
# Retain one key for matching and the two actual names in the new table.
levels_by_decile <- function(path) {
  scores <- fread(file.path(path,"level_strata.tsv"))
  scores[,lapply(.SD,mean),by=.(stratifier,q),
          .SDcols=c("ub_eff_heldout","ac_eff","p12_ub","p12_ac","dev_ub","dev_ac")]
}
earlier <- levels_by_decile(old)
present <- levels_by_decile(now)
earlier[,matching:=ifelse(stratifier=="ctrl_ac_level","ctrl_ac_level_onedate",stratifier)]
present[,matching:=stratifier]
choice <- paired(earlier,present,c("matching","q"))
stopifnot(all(choice$stratifier_new==choice$matching))
panel <- fread(file.path(now,"figure_panelD.tsv"))[order(q)]
measured <- present[stratifier=="ctrl_ac_level_onedate"][order(q)]
stopifnot(max(abs(panel$ub-measured$ub_eff_heldout))<1e-12,
          max(abs(panel$ac-measured$ac_eff))<1e-12)
write_precise(choice,file.path(out,"level_strata_compare.tsv"))

# 25t.4  Distinguish changes in a mean from changes in a unit's sign ----
# Matched PC1 estimates are signed relative to a comparator in the same
# cell. The unpaired tables ask about changes within a territory alone.
aggregate_cells <- function(name,ids) {
  previous <- fread(file.path(old_comp,name),na.strings="NA")
  current <- fread(file.path(comp,name),na.strings="NA")
  x <- paired(previous,current,ids)
  x[,change:=mean_new-mean_old]
  x[,n_neg_changed:=n_neg_new!=n_neg_old]
  x[,affected:=age=="P12" | mark=="ring1b"]
  stopifnot(all(x[affected==FALSE,change]==0))
  print(x[,.(n=.N,largest=max(abs(change)),sign_count_changes=sum(n_neg_changed)),by=affected])
  x
}
matched <- aggregate_cells("matched_contrasts.tsv",c("focal","pc","mark","age"))
unmatched <- aggregate_cells("summary.tsv",c("mark","age","table","pcq","dist","pcAB"))
write_precise(matched,file.path(out,"compartment_matched_compare.tsv"))
write_precise(unmatched,file.path(out,"compartment_summary_compare.tsv"))
cat("Saved numerical release differences in",out,"\n")
