# 28_specificity/section_28k_changes.R
# When the reference is corrected, are we still testing the same peaks
# and the same sampled quiet windows?
# Unit: one selection event linked to a peak ID, draw and genomic span.
# Inputs: the 28d–e null tables and recorded tail and band memberships.
# Outputs: tables/changes/* membership counts and changed peak IDs.
# Working directory: research/R
# Rscript 28_specificity/section_28k_changes.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_specificity/measure_tails.R")
source("28_specificity/selection_changes.R")
root <- peak_result_dir("28_specificity","tables")
comparisons <- list(mask_fixed=c("local","fixed"),mask_redrawn=c("local","corrected"),
                    width=c("float32","width_only"),cre_filter=c("width_only","global"))
selection <- Sys.getenv("BAP1_QUIET_CHANGE")
if (nzchar(selection)) comparisons <- comparisons[intersect(names(comparisons),strsplit(selection,",",fixed=TRUE)[[1L]])]
stopifnot(length(comparisons)>0L)

# 28k.1  Follow a domain through its first loss-tail selection ----
# The saved bits refer to eligible rows, then to the zero-based peak
# index used in the quiet controls. They are not chromosomal positions.
example <- "me3_me3_all_10_cre_excluded_q01.rds"
membership <- readRDS(file.path(root,"local/effects/membership",example))
sites <- readRDS(file.path(root,"local/null/me3_peaks.rds"))
losses <- tail_ids(membership$peaks)
print(sites[head(losses),.(chrom,start,end,T)])
cat(length(losses),"domains entered the first global loss tail.\n")

# 28k.2  Separate a changed offset from a changed random sample ----
# Clipping the mask to its chromosome restores previously lost chr6
# bins. The fixed comparison retains the original quiet locations.
# The redrawn comparison repeats sampling on the corrected genome.
for (contrast in names(comparisons)) {
  pair <- comparisons[[contrast]]
  paths <- file.path(root,pair)
  out <- file.path(root,"changes",contrast)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  trace <- fread(file.path(paths[1L],"effects/selection_trace.tsv.gz"),na.strings="NA")
  alternate <- fread(file.path(paths[2L],"effects/selection_trace.tsv.gz"),na.strings="NA")
  if (!"draw" %in% names(trace)) {
    trace[,draw:=ifelse(null=="peaks","-","pooled")]
    alternate[,draw:=ifelse(null=="peaks","-","pooled")]
  }
  trace[,id:=paste(universe,subset,tmin,cre,ref,sep="_")]
  alternate[,id:=paste(universe,subset,tmin,cre,ref,sep="_")]
  identity <- c("id","null","draw","weighting","rank","sel","held","tail","direction")
  stopifnot(identical(as.data.frame(trace[,..identity]),as.data.frame(alternate[,..identity])))
  trace[,n_updated:=alternate$n_selected]
  packets <- unique(trace[,.(universe,ref,id)])
  sources <- unique(packets[,.(universe,ref)])
  tails <- bands <- membership_ids <- domains <- eligibility <- list()
  for (j in seq_len(nrow(sources))) {
    family <- sources$universe[j]
    reference <- sources$ref[j]
    maps <- list()
    for (kind in c("peaks","primary","samewidth","binomial")) {
      tables <- lapply(paths,function(path) {
        directory <- file.path(path,"null")
        if (kind=="peaks") return(readRDS(file.path(directory,paste0(family,"_peaks.rds"))))
        reference_table(directory,family,reference,kind)
      })
      map <- draw_mapping(tables[[1L]],tables[[2L]],kind)
      maps[[kind]] <- map
      population <- selection_change(map,seq_len(nrow(tables[[1L]])),seq_len(nrow(tables[[2L]])))
      domains[[paste(family,reference,kind)]] <- cbind(universe=family,ref=reference,null=kind,
                                                        as.data.table(as.list(population)))
      rm(tables)
    }

    # 28k.3  Compare each eligible set before comparing its ranked members ----
    # A control draw can belong to both sets but represent two different
    # locations. Count both overlap by draw and overlap by draw AND span.
    for (tag in packets[universe==family & ref==reference,id]) {
      sets <- lapply(paths,function(p) readRDS(file.path(p,"effects/membership",paste0(tag,".rds"))))
      left <- sets[[1L]]
      right <- sets[[2L]]
      stopifnot(identical(names(left),names(right)))
      for (group in setdiff(names(left),"density")) {
        kind <- sub(" .*","",group)
        which_draw <- if(kind=="peaks") "-" else sub("^.* ","",group)
        a <- left[[group]]
        b <- right[[group]]
        key <- paste(tag,group)
        support <- selection_change(maps[[kind]],a$rows,b$rows)
        eligibility[[key]] <- cbind(id=tag,null=kind,draw=which_draw,as.data.table(as.list(support)))
        for (scheme in intersect(names(a),c("tail","unweighted","Tmatched"))) {
          weight <- if(scheme=="tail") "none" else scheme
          lookup <- trace[id==tag & null==kind & draw==which_draw & weighting==weight]
          change <- rank_changes(maps[[kind]],a,b,scheme)
          stopifnot(nrow(lookup)==nrow(change),all(lookup$n_selected==change$before),
                    all(lookup$n_updated==change$after))
          tails[[paste(key,weight)]] <- cbind(lookup[,..identity],change)
        }

        # 28k.4  Compare threshold crossings on the same observed peaks ----
        # Calls require both pairs of dates to cross the relevant band.
        # A new calibration can change the calls even for fixed peak ranks.
        if (!is.null(a$band)) {
          result <- band_changes(left,right,maps,group)
          bands[[key]] <- cbind(id=tag,band=kind,draw=which_draw,result$counts)
          if (nrow(result$ids)) membership_ids[[key]] <- cbind(id=tag,band=kind,draw=which_draw,result$ids)
        }
      }
    }
    cat(format(Sys.time()),contrast,family,reference,"selections checked\n")
  }
  changes <- rbindlist(tails)
  decisions <- rbindlist(bands)
  altered <- rbindlist(membership_ids)
  if (!ncol(altered)) altered <- data.table(id=character(),band=character(),draw=character(),
      test=character(),peak=integer(),transition=character())
  stopifnot(nrow(changes)==nrow(trace),nrow(altered)==decisions[set=="peaks",sum(lost+gained)])
  print(changes[,.(tests=.N,changed=sum(lost+gained>0L),removed=sum(lost),added=sum(gained),
                    same_ID_new_address=sum(moved)),by=null])
  print(decisions[set=="peaks",.(decisions=.N,changed=sum(lost+gained>0L),removed=sum(lost),
                                   added=sum(gained)),by=band])
  write_precise(rbindlist(domains),file.path(out,"population.tsv"))
  write_precise(rbindlist(eligibility),file.path(out,"eligible.tsv"))
  write_precise(changes,file.path(out,"tail_assignments.tsv.gz"))
  write_precise(decisions,file.path(out,"band_assignments.tsv.gz"))
  write_precise(altered,file.path(out,"changed_peak_calls.tsv.gz"))
  cat("Saved assignment and address comparisons in",out,"\n")
}
