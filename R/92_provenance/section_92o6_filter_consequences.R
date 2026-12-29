# 92_provenance/section_92o6_filter_consequences.R
# Can a one-base change in the public peak universe move a fixed-site FDR call?
# Unit  full adult H2AK119ub site in 12 reassessed public libraries, under seven filters
# Inputs  91c–f and 91i–j in both coordinate versions
# Outputs  92_provenance/tables/overlay/consequences/filter_*.tsv[.gz]
# Working directory  research/R. Rscript 92_provenance/section_92o6_filter_consequences.R
# The laboratory BAMs of the nominated 6v6 sheet are missing. This
# emulation uses the public fragment archive for both coordinate versions.

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
initial <- "91_alignment/tables"
new <- "92_provenance/tables/overlay/alignment"
out <- "92_provenance/tables/overlay/consequences"
model <- "adultub_fullpeak"
read_inputs <- function(root) readRDS(file.path(root,"matrices",paste0(model,".rds")))
original <- read_inputs(initial)
corrected <- read_inputs(new)
stopifnot(identical(names(original$counts),names(corrected$counts)))

# 92o6.1  Mark every changed count before fitting the genotype model -------
# A one-base increase can admit a pair at the first site it touches. If
# the same molecule also hits another site, it instead becomes ambiguous.
# All filtered molecules still enter the original normalization depth.
inputs <- sites <- list()
for (id in names(original$counts)) {
    old <- original$counts[[id]]
    current <- corrected$counts[[id]]
    stopifnot(identical(dimnames(old),dimnames(current)))
    delta <- current-old
    inputs[[id]] <- data.table(library=colnames(current),changed=colSums(delta!=0),
              new_assignments=colSums(pmax(delta,0)),lost_assignments=colSums(pmax(-delta,0)),
              difference=colSums(delta))
    sites[[id]] <- data.table(site=as.integer(rownames(old)),
            libraries=rowSums(delta!=0),gain=rowSums(pmax(delta,0)),loss=rowSums(pmax(-delta,0)))
}
sample_changes <- rbindlist(inputs,idcol="setting")
site_changes <- rbindlist(sites,idcol="setting")
print(sample_changes[setting=="Q15"])
write_precise(sample_changes,file.path(out,"filter_sample_counts.tsv"))

# 92o6.2  Hold the model and FDR family fixed ----------------------------
# Keep the reported workbook coordinates in the key. Compare both the
# sign of the fitted ratio and the significance decision. A changed fit
# at an unchanged count vector may reflect a new dispersion trend.
read_calls <- function(root) {
    file <- file.path(root,"calls",paste0(model,"_sites.tsv.gz"))
    fread(file)[grepl("^chr[0-9]+$",chrom)]
}
a <- read_calls(initial)
b <- read_calls(new)
keys <- c("setting","site","chrom","start","end","call")
joined <- merge(a,b,by=keys,suffixes=c("_old","_new"),all=TRUE)
stopifnot(nrow(joined)==nrow(a),nrow(joined)==nrow(b),all(joined$start0_new+1L==joined$start0_old),
          all(joined$included_old==joined$included_new))
joined[site_changes,on=.(setting,site),`:=`(changed_libraries=i.libraries,gain=i.gain,loss=i.loss)]
stopifnot(!anyNA(joined$changed_libraries))
joined[,`:=`(fold_shift=lfc_new-lfc_old,q_shift=q_new-q_old,
          gained=current_new!=0 & current_old==0,lost=current_new==0 & current_old!=0,
          reversed=current_new*current_old<0,estimate_crossing=lfc_new*lfc_old<0)]
summary <- joined[,.(tested=.N,altered_counts=sum(changed_libraries>0),
             signed_estimates_switched=sum(estimate_crossing,na.rm=TRUE),
             previous=sum(current_old!=0),revised=sum(current_new!=0),
             gains=sum(gained),losses=sum(lost),reversals=sum(reversed),
             changed_without_count_shift=sum(current_old!=current_new & changed_libraries==0L),
             max_fold_shift=max(abs(fold_shift),na.rm=TRUE),max_q_shift=max(abs(q_shift),na.rm=TRUE)),
             by=setting]
print(summary)
disagreements <- joined[current_old!=current_new]
print(head(disagreements[,.(setting,chrom,start,end,changed_libraries,q_old,q_new,current_old,current_new)]))
write_precise(summary,file.path(out,"filter_calls.tsv"))
write_precise(joined,file.path(out,"filter_sites.tsv.gz"))
write_precise(disagreements,file.path(out,"filter_decision_changes.tsv"))

# 92o6.3  Contrast this with the earlier fragment midpoint classification -
# There are 75 libraries here and distinct options for filtering repeated
# coordinates. Confirm that none of the primary class contrasts moved.
read_summary <- function(folder) fread(file.path(folder,"class_effects_by_pair.tsv"))
earlier <- read_summary(initial)
now <- read_summary(new)
by <- c("mark","setting","pair")
overlay <- c("ov_up","ov_down","ov_invariant")
primary <- setdiff(names(earlier),c(by,overlay,paste0("ctrlshare_",overlay)))
stopifnot(identical(earlier[,c(by,primary),with=FALSE],now[,c(by,primary),with=FALSE]))
old <- melt(earlier,id.vars=by,measure.vars=overlay,variable.name="overlay",value.name="as_read")
updated <- melt(now,id.vars=by,measure.vars=overlay,variable.name="overlay",value.name="workbook")
changes <- merge(old,updated,by=c(by,"overlay"))
changes[,`:=`(difference=workbook-as_read,sign_change=sign(workbook)!=sign(as_read))]
print(changes[,.(largest=max(abs(difference),na.rm=TRUE),reversed=sum(sign_change,na.rm=TRUE)),by=mark])
write_precise(changes,file.path(out,"filter_class_effects.tsv"))
cat("Saved the altered count and FDR decisions under",out,"\n")
