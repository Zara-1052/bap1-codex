# 28_specificity/section_28b_peak_windows.R
# At which H3K27me3 domains and DiffBind peaks can a measured change
# be compared with unmarked DNA on the same chromosome?
# Unit: one BED interval and eight pooled fragment counts.
# Inputs: 28a genomic sums, control peaks, DiffBind calls, Cre and
# blacklist annotations. Distinct releases preserve the global-only
# analysis and the later local references with both exclusions.
# Outputs: tables/*/ annotated peaks, Hox measurements,
# and a separate historical record of the earlier width failure.
# Working directory: research/R
# Rscript 28_specificity/section_28b_peak_windows.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("27_esc/window_features.R")
source("28_specificity/relative_signal.R")
root <- peak_result_dir("28_specificity","tables")
pool_dir <- file.path(root,"pools")
for (folder in c("local","global","float32","width_only","corrected")) dir.create(file.path(root,folder),showWarnings=FALSE)
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
lab <- Sys.getenv("LAB_RS","/data2/rs_256")
annotation <- file.path(lab,"workdir/Func_annotation_v2")
epi <- file.path(annotation,"subtracted_bedfiles/consensus/Epi")
adult <- file.path(repos,"early-modality/data/PI/adult")
cre <- read_bed(file.path(repos,"mariner_hi-c/tads/cre_artifact_blacklist.bed"))
black <- read_bed(file.path(annotation,"250123blacklist.bed"))
ac <- rbindlist(lapply(c("K27ac","K4me3","ATAC"),function(mark)
       read_bed(file.path(epi,paste0(mark,"_ctrl.bed")))))
me3 <- read_bed(file.path(epi,"K27me3_ctrl.bed"))
sets <- setNames(lapply(overlay_names[-1L],function(label)
         full_peak_bed(file.path(adult,paste0("K119ub_fullpeak_",label,".bed")))),overlay_names[-1L])
versions <- c("global","local","corrected")
displaced <- readRDS(file.path(pool_dir,"displaced_bins.rds"))
dates <- setNames(lapply(versions,function(v)readRDS(file.path(pool_dir,paste0(v,"_dates.rds")))),versions)
libraries <- fread(file.path(pool_dir,"libraries.tsv"),colClasses=list(character="date"))
hox <- data.table(cluster=c("HoxA","HoxB","HoxC","HoxD","HoxB_expanded"),
       chrom=c("chr6","chr11","chr15","chr2","chr11"),
       start=c(52100000L,96200000L,102900000L,74600000L,96150000L),
       end=c(52300000L,96400000L,103100000L,74800000L,96400000L))

# 28b.1  Keep full peaks, including those overlapping activity ----
# Activity, artifacts and Hox membership are exact BED overlap flags.
# Fragment assignment rounds each interval outward to 50 bp bin edges.
# Keep ub-up, down and invariant rows separate even at shared bin edges.
calls <- rbindlist(sets,idcol="set")
summits <- rbind(me3[,.(chrom,start,end,set="me3")],calls,use.names=TRUE)
summits[,order_id:=.I]
summits[,cre:=interval_counts(summits,cre)>0L]
summits[,blacklist:=interval_counts(summits,black)>0L]
summits[,active_overlap:=interval_counts(summits,ac)>0L]
summits[,hox:=NA_character_]
for (i in 1:4) {
  ids <- which(interval_counts(summits,hox[i])>0L)
  name <- hox$cluster[i]
  summits[ids,hox:=name]
}
pairs <- combn(names(sets),2L,simplify=FALSE)
shared <- rbindlist(lapply(pairs,function(k)
       data.table(first=k[1L],second=k[2L],overlaps=sum(interval_counts(sets[[k[1L]]],sets[[k[2L]]])>0L))))
print(shared)
# The global-only release also gave the composition after excluding
# every loss interval that touched the Cre mask.
outside_cre <- interval_counts(sets$down,cre)==0L
sets$down_cre_excluded <- sets$down[outside_cre]
write_precise(shared,file.path(root,"diffbind_overlaps.tsv"))

# 28b.2  Keep the cumulative denominator in the correct precision ----
# The source stored each bin's non-N fraction as a float32. Its first
# attempted genome-wide accumulation used that precision as well. Compute
# the same sequential sum at both precisions and preserve both widths.
prefix_bp <- function(fraction,readable,carry,precision) {
  amount <- fraction*50
  amount[!readable] <- 0
  values <- np$asarray(c(carry,amount),dtype=precision)
  as.numeric(reticulate::py_to_r(np$cumsum(values,dtype=precision)))
}
corrected <- historical <- 0
chromosomes <- revised <- hox_libraries <- hox_offsets <- revised_hox <- composition <- list()
for (chr in mouse_autosomes) {
  bins <- readRDS(file.path(pool_dir,paste0(chr,".rds")))
  label <- as.integer(bins$lab)
  readable <- label!=7L
  x <- summits[chrom==chr]
  b0 <- x$start%/%50L
  b1 <- (x$end-1L)%/%50L+1L
  whole <- prefix_bp(bins$rf,readable,corrected,"float64")
  faulty <- prefix_bp(bins$rf,readable,historical,"float32")
  corrected <- tail(whole,1L)
  historical <- tail(faulty,1L)
  x[,b0:=bins$offset+start%/%50L]
  x[,b1:=bins$offset+(end-1L)%/%50L+1L]
  x[,readable_bp:=sum_ranges(whole,start%/%50L,(end-1L)%/%50L+1L)]
  x[,faulty_bp:=sum_ranges(faulty,start%/%50L,(end-1L)%/%50L+1L)]
  x[,readable_bins:=sum_ranges(c(0L,cumsum(readable)),start%/%50L,(end-1L)%/%50L+1L)]
  before <- historical_mask(bins,chr,displaced)
  values <- measure_intervals(b0,b1,before,dates$local,"local")
  if (chr %in% displaced$chrom) {
    revised[[chr]] <- measure_intervals(b0,b1,bins,dates$corrected,"corrected")
  }
  chromosomes[[chr]] <- cbind(x,values)

  # 28b.3  Keep exact Hox cluster and broad class supports ----
  # The predeclared HoxB window does not contain Hoxb13. Measure a
  # second window extending 50 kb to the left, retaining the first.
  clusters <- hox[chrom==chr]
  if (nrow(clusters)) {
    in_peak <- overlap_bins(me3[chrom==chr],length(label))
    fragment <- vapply(libraries$srr,function(srr)
       readRDS(file.path("22_ubiquitin/tables/midpoints",paste0(srr,"_",chr,".rds"))),integer(length(label)))
    for (j in seq_len(nrow(clusters))) {
      row <- clusters[j]
      left <- row$start%/%50L
      right <- (row$end-1L)%/%50L+1L
      index <- (left+1L):right
      hox_offsets[[row$cluster]] <- cbind(cluster=row$cluster,
            measure_intervals(left,right,before,dates$local,"local"))
      revised_hox[[row$cluster]] <- cbind(cluster=row$cluster,
            measure_intervals(left,right,bins,dates$corrected,"corrected"))
      for (part in c("me3_peak_bins","whole_interval")) {
        use <- index[readable[index]]
        if (part=="me3_peak_bins") use <- use[in_peak[use]]
        measured <- as.numeric(colSums(fragment[use,,drop=FALSE]))
        bp <- as.numeric(reticulate::py_to_r(np$sum(np$asarray(bins$rf[use]*50,dtype="float32"))))
        hox_libraries[[paste(row$cluster,part)]] <- cbind(cluster=row$cluster,region=part,
           readable_bp=bp,n_bins=length(use),libraries[,.(library,genotype,date)],count=measured,
           readable_total=libraries$readable_total,share=measured/libraries$readable_total)
      }
    }
  }
  ctrl <- rowSums(bins$counts[,startsWith(colnames(bins$counts),"c_"),drop=FALSE])
  mut <- rowSums(bins$counts[,startsWith(colnames(bins$counts),"m_"),drop=FALSE])
  for (kind in names(sets)) {
    use <- which(overlap_bins(sets[[kind]][chrom==chr],length(label)) & readable)
    composition[[paste(chr,kind)]] <- rbindlist(lapply(0:6,function(k) {
      selected <- use[label[use]==k]
      data.table(chrom=chr,set=kind,cls=class_names[k+1L],readable_bp_bins=length(selected)*50,
         ctrl_frags=sum(ctrl[selected]),mut_frags=sum(mut[selected]))
    }))
  }
  cat(format(Sys.time()),chr,nrow(x),"intervals, cumulative readable bp",corrected,"earlier",historical,"\n")
  gc(verbose=FALSE)
}

# 28b.4  Express changes relative to the chosen baseline ----
# Each region and date gets a share pseudocount of one fragment at
# average genotype depth. A whole-set comparison in 28e uses raw sums.
peaks <- rbindlist(chromosomes)[order(order_id)]
hox_counts <- rbindlist(hox_libraries)
hox_info <- rbindlist(hox_offsets)
composition <- rbindlist(composition)
coverage <- composition[,.(n_intervals=nrow(sets[[set[1L]]]),readable_bp_bins=sum(readable_bp_bins),
                  ctrl_frags=sum(ctrl_frags),mut_frags=sum(mut_frags)),by=.(set,cls)]
coverage[,frac_territory:=readable_bp_bins/sum(readable_bp_bins),by=set]
coverage[,frac_ctrl_frags:=ctrl_frags/sum(ctrl_frags),by=set]
coverage[,frac_mut_frags:=mut_frags/sum(mut_frags),by=set]
write_precise(coverage,file.path(root,"global/diffbind_composition.tsv"))
write_precise(coverage[set!="down_cre_excluded"],file.path(root,"diffbind_composition.tsv"))
write_precise(hox_counts,file.path(root,"hox_libraries_all.tsv"))
write_precise(hox_counts[cluster!="HoxB_expanded",!"n_bins"],file.path(root,"hox_library_shares.tsv"))
for (version in versions) {
  offsets <- dates[[version]]
  refs <- c("q01","q0",if(version!="global") c("local250","local1000"))
  current <- copy(peaks)
  if (version=="corrected") {
    for (chromosome in names(revised)) {
      update <- revised[[chromosome]]
      current[chrom==chromosome,(names(update)):=update]
    }
    for (reference in c("q01","q0")) {
      for (j in seq_len(nrow(offsets))) {
        field <- paste0("off_",reference,"_",offsets$date[j])
        current[,(field):=offsets[[paste0(reference,"_shift")]][j]]
      }
    }
    hox_info <- rbindlist(revised_hox)
  }
  current[,order_id:=NULL]
  if (version=="global") {
    remove <- c("blacklist",grep("^(off_|localq_bins_)",names(current),value=TRUE))
    current[,(remove):=NULL]
  } else current[,readable_bins:=NULL]
  fractions <- date_matrices(current,offsets)
  ratio <- region_change(fractions$mut,fractions$ctrl,offsets)
  for (ref in refs) {
    baseline <- offset_matrix(current,offsets,ref)
    delta <- ratio-baseline
    fields <- paste0("excess_",ref,"_",offsets$date)
    current[,(fields):=as.data.table(delta)]
  }
  for (universe in c("me3","ub")) {
    subset <- current[(set=="me3")==(universe=="me3")]
    if (version=="global") {
      # The run-2 log records offsets including Cre. Correct the
      # cumulative width separately while preserving that older mask.
      for (method in c("float32","width_only")) {
        early <- copy(subset)
        if (method=="float32") early[,readable_bp:=faulty_bp]
        early[,faulty_bp:=NULL]
        old_offsets <- readRDS(file.path(pool_dir,paste0(method,"_dates.rds")))
        m <- date_matrices(early,old_offsets)
        base <- region_change(m$mut,m$ctrl,old_offsets)
        for (ref in c("q01","q0")) {
          fields <- paste0("excess_",ref,"_",old_offsets$date)
          early[,(fields):=as.data.table(base-offset_matrix(early,old_offsets,ref))]
        }
        saveRDS(early,file.path(root,method,paste0("peaks_",universe,".rds")))
      }
    }
    subset[,faulty_bp:=NULL]
    saveRDS(subset,file.path(root,version,paste0("peaks_",universe,".rds")))
    write_precise(subset,file.path(root,version,paste0("peaks_",universe,".tsv.gz")))
  }

  hox_dates <- hox_counts[,.(readable_bp=readable_bp[1L],mut_count=sum(count[genotype=="mut"]),
                 ctrl_count=sum(count[genotype=="ctrl"])),by=.(cluster,region,date)]
  ix <- match(hox_dates$date,offsets$date)
  position <- match(hox_dates$cluster,hox_info$cluster)
  hox_dates[,log2_share_ratio:=log2_number((mut_count/offsets$N_mut[ix])/(ctrl_count/offsets$N_ctrl[ix]))]
  for (ref in refs) {
    baseline <- if(version=="global") offsets[[paste0(ref,"_shift")]][ix] else
                  offset_matrix(hox_info,offsets,ref)[cbind(position,ix)]
    hox_dates[,(paste0("excess_",ref)):=log2_share_ratio-baseline]
  }
  if (version!="global") for (name in grep("^localq_bins_",names(hox_info),value=TRUE))
      hox_dates[,(name):=hox_info[[name]][position]]
  write_precise(hox_dates[cluster!="HoxB_expanded"],file.path(root,version,"hox_by_date.tsv"))
  write_precise(hox_dates[cluster %in% c("HoxB","HoxB_expanded")],file.path(root,version,"hoxb_boundaries.tsv"))
}
widths <- peaks[,.(chrom,start,end,set,readable_bp,faulty_bp,change=readable_bp-faulty_bp)]
print(widths[,.(n=.N,altered=sum(change!=0),earlier_empty=sum(faulty_bp==0),
                 recovered=sum(faulty_bp==0 & readable_bp>0),worst=max(abs(change))),by=set])
write_precise(widths,file.path(root,"float32/width_consequences.tsv.gz"))
cat("Saved both peak releases and float32 diagnostic widths in",root,"\n")
