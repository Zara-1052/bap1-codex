# 23_peak_coordinates/section_23co14_selected_losses.R
# Do the same peaks and control draws enter the two-date tests?
# Unit    one selection event under a fixed release, sample split, reference, rank and tail fraction
# Inputs  28d observations, 28e eligibility, membership and selection tables under both coordinate choices
# Outputs eligible, selected and reclassified IDs, tail memberships and revised quiet positions
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co14_selected_losses.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("23_peak_coordinates/paired_measurements.R")
study <- "28_specificity"
original <- file.path(study,"tables")
revised <- file.path(out,study)
releases <- c("float32","width_only","global","local","fixed","corrected")
source("28_specificity/measure_tails.R")
source("28_specificity/selection_changes.R")
destination <- file.path(summary_dir,"specificity_membership")
dir.create(destination,showWarnings=FALSE)
requested <- Sys.getenv("BAP1_QUIET_RELEASE")
if (nzchar(requested)) releases <- intersect(releases,strsplit(requested,",",fixed=TRUE)[[1L]])
stopifnot(length(releases)>0L)

# 23co14.1  Read one packed event using its own eligibility list ----
# Membership refers to the order among eligible sites. Restore the row
# in the whole peak table, then compare the same numbered peak test.
first <- "ub_ub_consensus_10_cre_excluded_q01.rds"
before <- readRDS(file.path(original,"corrected/effects/membership",first))
after <- readRDS(file.path(revised,"corrected/effects/membership",first))
x <- tail_ids(before$peaks)
y <- tail_ids(after$peaks)
cat("First ub tail",length(x),"to",length(y),"peaks. Entered",length(setdiff(y,x)),
    "and left",length(setdiff(x,y)),"\n")
print(head(setdiff(y,x)-1L))

# 23co14.2  Align by physical peak, or by source peak and draw ----
# The one-base change is the intended change at the same peak.
# Express the new left coordinate in the original worksheet convention
# *only* when joining the two IDs. A quiet draw can move to another
# chromosome. Keep that relocation distinct from selection by ID.
map_ids <- function(folder,release,family,reference,kind) {
  null <- file.path(folder,release,"null")
  if (kind=="peaks") return(readRDS(file.path(null,paste0(family,"_peaks.rds"))))
  reference_table(null,family,reference,kind)
}
match_rows <- function(release,family,reference,kind) {
  old <- map_ids(original,release,family,reference,kind)
  new <- map_ids(revised,release,family,reference,kind)
  if (family=="ub" && kind %in% c("peaks","binomial")) new[,start:=start+1L]
  match <- draw_mapping(old,new,kind)
  list(mapping=match,size_before=nrow(old),size_after=nrow(new))
}
trace_decisions <- function(folder,release) {
  d <- fread(file.path(folder,release,"effects/selection_trace.tsv.gz"))
  if (!"draw" %in% names(d)) d[,draw:=ifelse(null=="peaks","-","pooled")]
  d[,id:=paste(universe,subset,tmin,cre,ref,sep="_")]
  d
}
id_fields <- c("id","null","draw","weighting","rank","sel","held","tail","direction")

# 23co14.3  Compare all eligible sets and observed or reference tails ----
# Rank ties can add rows past the nominal fraction. Keep the actual
# selected counts, not the nominal percentages. The full draw mappings
# are saved in 28c–e. Save each changed observed peak ID separately.
for (release in releases) {
  trace <- trace_decisions(original,release)
  revised_trace <- trace_decisions(revised,release)
  stopifnot(identical(as.data.frame(trace[,..id_fields]),as.data.frame(revised_trace[,..id_fields])))
  trace[,updated:=revised_trace$n_selected]
  packets <- unique(trace[,.(universe,ref,id)])
  sources <- unique(packets[,.(universe,ref)])
  eligible <- tails <- bands <- changed_bands <- changed_peaks <- list()
  for (j in seq_len(nrow(sources))) {
    family <- sources$universe[j]
    reference <- sources$ref[j]
    maps <- list()
    for (kind in c("peaks","primary","samewidth","binomial")) {
      m <- match_rows(release,family,reference,kind)
      maps[[kind]] <- m$mapping
    }
    for (tag in packets[universe==family & ref==reference,id]) {
      file <- file.path(release,"effects/membership",paste0(tag,".rds"))
      left <- readRDS(file.path(original,file))
      right <- readRDS(file.path(revised,file))
      stopifnot(identical(names(left),names(right)))
      for (group in setdiff(names(left),"density")) {
        kind <- sub(" .*","",group)
        which_draw <- if(kind=="peaks") "-" else sub("^.* ","",group)
        a <- left[[group]]
        b <- right[[group]]
        label <- paste(tag,group)
        support <- selection_change(maps[[kind]],a$rows,b$rows)
        eligible[[label]] <- cbind(id=tag,null=kind,draw=which_draw,as.data.table(as.list(support)))
        for (scheme in intersect(names(a),c("tail","unweighted","Tmatched"))) {
          weight <- if(scheme=="tail") "none" else scheme
          lookup <- trace[id==tag & null==kind & draw==which_draw & weighting==weight]
          differences <- rank_changes(maps[[kind]],a,b,scheme)
          stopifnot(nrow(lookup)==nrow(differences),all(lookup$n_selected==differences$before),
                    all(lookup$updated==differences$after))
          tails[[paste(label,weight)]] <- cbind(lookup[,..id_fields],differences)
          if (kind=="peaks") for (k in which(differences$lost+differences$gained>0L)) {
            prior <- tail_ids(a,scheme,k)
            now <- tail_ids(b,scheme,k)
            entered <- setdiff(now,prior)
            left_set <- setdiff(prior,now)
            delta <- data.table(peak=c(entered,left_set)-1L,
              transition=rep(c("enter","leave"),c(length(entered),length(left_set))))
            changed_peaks[[paste(label,k)]] <- cbind(lookup[k,..id_fields],delta)
          }
        }
        # 23co14.4  Repeat for strict two-split band crossings ----
        if (!is.null(a$band)) {
          result <- band_changes(left,right,maps,group)
          bands[[label]] <- cbind(id=tag,band=kind,draw=which_draw,result$counts)
          if (nrow(result$ids)) changed_bands[[label]] <- cbind(id=tag,band=kind,draw=which_draw,result$ids)
        }
      }
    }
    cat(release,family,reference,"rank and band comparisons complete.\n")
  }
  change <- rbindlist(tails)
  calls <- rbindlist(bands)
  peak_ids <- rbindlist(changed_peaks)
  band_ids <- rbindlist(changed_bands)
  stopifnot(nrow(change)==nrow(trace),nrow(peak_ids)==change[null=="peaks",sum(lost+gained)],
            nrow(band_ids)==calls[set=="peaks",sum(lost+gained)])
  print(change[,.(tested=.N,changed=sum(lost+gained>0),lost=sum(lost),gained=sum(gained),
                relocated=sum(moved)),by=null])
  place <- file.path(destination,release)
  dir.create(place,showWarnings=FALSE)
  write_precise(rbindlist(eligible),file.path(place,"eligible.tsv"))
  write_precise(change,file.path(place,"tails.tsv.gz"))
  write_precise(calls,file.path(place,"bands.tsv.gz"))
  write_precise(peak_ids,file.path(place,"tail_peak_ids.tsv.gz"))
  write_precise(band_ids,file.path(place,"band_peak_ids.tsv.gz"))
  cat("Saved selection and address changes in",place,"\n")
}
