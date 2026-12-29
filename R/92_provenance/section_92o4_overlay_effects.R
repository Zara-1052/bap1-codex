# 92_provenance/section_92o4_overlay_effects.R
# Does restoring the first base of a full-width peak change the reported fold shifts?
# Unit  assayed library, matched collection date or replicate pair in each release
# Inputs  22e, 22n, 25f and 25g with BAP1_PEAK_START unset and set to workbook,
#         plus the original and revised counts in 92o3b–d
# Outputs  92_provenance/tables/overlay/consequences/ with sample and interval effects
# Working directory  research/R. Rscript 92_provenance/section_92o4_overlay_effects.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
root <- "92_provenance/tables/overlay"
out <- file.path(root,"consequences")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
earlier <- "22_ubiquitin/tables"
other <- "25_assays/tables"
overlay <- paste0("ov_",overlay_names[-1L])
labels <- class_names[1:7]
libraries <- fread(file.path(earlier,"library_key.tsv"),colClasses=list(character=c("date","unit")))
by_class <- fread(file.path(root,"counts_by_rule.tsv.gz"))

# 92o4.1  Which sample measurements changed? -----------------------------
# Excluded bins can affect an overlay numerator in the historical release.
# Sum the raw and unique midpoint changes separately, with and without
# the readable-bin filter, before dividing by the common library depth.
by_class[libraries,on="library",`:=`(assay=i.assay,stage=i.stage,genotype=i.genotype,date=i.date,input=i.input)]
by_class[,primary:=version==ifelse(input=="lab_bam","read1","full")]
by_class[,`:=`(raw_depth=sum(raw_original[class!="unreadable"]),depth=sum(original[class!="unreadable"])),
         by=.(library,version)]
sample_totals <- function(x) {
    x[overlay!="none",.(before=sum(original),after=sum(current),raw_before=sum(raw_original),
           raw_after=sum(raw_current),depth=depth[1],raw_depth=raw_depth[1]),
           by=.(library,assay,stage,date,genotype,version,primary,overlay)]
}
samples <- rbindlist(list(historical=sample_totals(by_class),
                       readable=sample_totals(by_class[class!="unreadable"])),idcol="definition")
samples[,`:=`(reassigned=after-before,raw_reassigned=raw_after-raw_before,
              change_per_million=1e6*(after-before)/depth)]
print(samples[definition=="readable" & primary==TRUE][order(-abs(change_per_million))][1:4])
print(samples[primary==TRUE,.(reassigned=sum(reassigned),maximum=max(reassigned)),
              by=.(definition,overlay)])
write_precise(samples,file.path(out,"library_effects.tsv"))

# 92o4.2  Compare like denominators within each timing definition ---------
# Join before subtraction and fail on a partial key. A missing log ratio
# contributes no direction. Summaries preserve differences at full precision.
measure_change <- function(old,new,keys,fields) {
    stopifnot(!anyDuplicated(old,by=keys),!anyDuplicated(new,by=keys))
    first <- melt(old,id.vars=keys,measure.vars=fields,variable.name="quantity",value.name="as_read",
                  variable.factor=FALSE)
    second <- melt(new,id.vars=keys,measure.vars=fields,variable.name="quantity",value.name="workbook",
                   variable.factor=FALSE)
    unmatched <- first[!second,on=c(keys,"quantity")]
    if (nrow(unmatched) || nrow(first)!=nrow(second)) {
        print(head(unmatched))
        stop("Check matched measurement identities")
    }
    x <- merge(first,second,by=c(keys,"quantity"))
    x[,`:=`(difference=workbook-as_read,changed_na=is.na(workbook)!=is.na(as_read),
            changed_sign=sign(workbook)!=sign(as_read))]
    x
}
dates <- rbindlist(lapply(c("readable","historical"),function(method) {
    name <- if (method=="readable") "date_effects.tsv" else "historical/date_effects.tsv"
    old <- fread(file.path(earlier,name),colClasses=list(character="date"))
    new <- fread(file.path(root,name),colClasses=list(character="date"))
    z <- measure_change(old,new,c("mark","date","n_ctrl","n_mut"),c(labels,"quiet","outside_peaks",overlay))
    z[,definition:=method]
}))
stopifnot(all(dates[!quantity %in% overlay,difference]==0))
print(dates[quantity %in% overlay,.(largest=max(abs(difference)),direction_changes=sum(changed_sign)),
          by=.(mark,definition)])
write_precise(dates,file.path(out,"adult_date_effects.tsv"))

# Compare the exact and snapped peak tests separately. The origin also
# affects exact memberships whose first base lies in an already-hit bin.
geometry <- function(base) fread(file.path(base,"geometry/variant_date_effects.tsv"))
exact <- measure_change(geometry(earlier),geometry(root),c("date","variant"),
                c("ub_up","ub_down","ub_up_any","ub_down_any","me3_only_minus_quiet"))
print(exact[,.(largest=max(abs(difference)),direction_changes=sum(changed_sign)),by=variant])
write_precise(exact,file.path(out,"geometric_effects.tsv"))

# 92o4.3  Examine every pair and date of the other assays -----------------
# The pair-minimum and first-read experiments have different numerators.
# Compare each to its own prior value before averaging over collections.
read_assay <- function(base) fread(file.path(base,"share/unit_effects.tsv"),
                                  colClasses=list(character="unit"))
pair_key <- c("definition","assay","route","dedup","unit_type","unit","primary","n_ctrl","n_mut")
pair_values <- c(overlay,paste0(overlay,"_minus_quiet"),"me3_only_minus_quiet","active_minus_quiet")
assay <- measure_change(read_assay(other),read_assay(file.path(root,"assays")),pair_key,pair_values)
stopifnot(all(assay[!startsWith(quantity,"ov_"),difference]==0))
summary <- assay[,.(n=.N,largest=max(abs(difference)),earlier=mean(as_read),updated=mean(workbook),
                  direction_changes=sum(changed_sign)),by=.(assay,definition,route,dedup,unit_type,quantity)]
print(summary[definition=="readable" & route=="pairs" & dedup=="unique"][order(-largest)][1:4])
write_precise(assay,file.path(out,"assay_unit_effects.tsv"))
write_precise(summary,file.path(out,"assay_summary.tsv"))

# 92o4.4  Does any effect cross the control-enrichment gate? --------------
# In 25g changes to either measured support or genomic territory can
# change which excess ratios are interpreted. Keep numerical and
# eligibility changes separate for all thresholds and pair definitions.
a <- fread(file.path(other,"excess/snr_diagnostic.tsv"),colClasses=list(character="unit"))
b <- fread(file.path(root,"assays/excess/snr_diagnostic.tsv"),colClasses=list(character="unit"))
keys <- c("release","assay","unit_type","unit")
flags <- grep("^unstable_",names(a),value=TRUE)
old_flags <- melt(a,id.vars=keys,measure.vars=flags,variable.factor=FALSE,value.name="earlier")
new_flags <- melt(b,id.vars=keys,measure.vars=flags,variable.factor=FALSE,value.name="current")
eligibility <- merge(old_flags,new_flags,by=c(keys,"variable"),all=TRUE)
eligibility[,crossed:=earlier!=current | xor(is.na(earlier),is.na(current))]
print(eligibility[crossed==TRUE])
write_precise(eligibility,file.path(out,"enrichment_flags.tsv"))
cat("Saved all coordinate comparisons under",out,"\n")
