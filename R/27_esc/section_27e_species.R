# 27_esc/section_27e_species.R
# How many mouse fragments remain after excluding possible fly alignments?
# Unit: a paired spot, then an autosomal span. A read aligning to both
# species, even ambiguously in one, contributes to neither total.
# Inputs: 27a and 27d keys, retained aligned fragments and mapper receipts.
# Both per-spot mapper streams survive only for the first H3K36me2 IP.
# Outputs: tables/species/ fragment RDS files, alternate placements,
# assignment counts, library totals and 16 sampling-block totals.
# Working directory: research/R
# Rscript 27_esc/section_27e_species.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/formats.R")
source("27_esc/paired_alignments.R")
source("27_esc/assign_species.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
archive <- file.path(work,"retained/polycomb/conway")
profiles <- c(hard=archive,full=file.path(archive,"full"))
study <- fread("27_esc/tables/sources/empty_vector.tsv")
blocks <- fread("27_esc/tables/sampling/conway_ev_ranges.tsv")
limits <- fread(file.path(work,"reference_data/mm10.fa.fai"),header=FALSE)
out <- "27_esc/tables/species"
dir.create(out,showWarnings=FALSE)
ip <- study[step==1L,run_accession]
placed <- spike <- qc <- library_blocks <- list()

# 27e.1  Reconcile the first IP from both alignment streams ----
# Use the same post-trim spot set in both mouse references. Keeping
# a suppressed fly spot in this exclusion is important when the mouse
# alignment is unique. Retain labels for all cross-species conflicts.
for (reference in names(profiles)) {
  folder <- profiles[[reference]]
  notes <- file.path(folder,"read_meta")
  parts <- as.data.table(jsonlite::fromJSON(file.path(notes,paste0(ip,"_blocks.json")))$parts)
  mouse <- mapped_spots(folder,parts,"mouse")
  fly <- mapped_spots(folder,parts,"fly")
  survived <- parts[species=="mouse",sum(number)]
  stopifnot(survived==parts[species=="fly",sum(number)])
  assigned <- species_assignment(mouse,fly,blocks[run==ip],survived)
  print(assigned$metrics)
  saveRDS(assigned,file.path(out,paste0(reference,"_IP.rds")))
  placed[[reference]] <- assigned$hits
  spike[[reference]] <- fly
}
stopifnot(identical(spike$hard,spike$full))

# 27e.2  Compare locations on common spot numbers ----
# The sequence submitted to each reference is the same. Only placements
# jointly observed on both references can be compared for a locus change.
shared <- merge(placed$hard,placed$full,by="spot",all=TRUE,suffixes=c("_hard","_full"))
shared[,`:=`(in_hard=!is.na(ch_hard),in_full=!is.na(ch_full))]
shared[,identical_position:=ch_hard==ch_full & left_hard==left_full &
         span_hard==span_full & forward_hard==forward_full]
shared[,subset:=fcase(!in_hard,"new",!in_full,"hard_only",identical_position,"both_same",default="both_changed")]
overlap <- shared[,.(run=ip,after_pairs=survived,hard=sum(in_hard),full=sum(in_full),
     both=sum(in_hard & in_full),hard_only=sum(!in_full),full_only=sum(!in_hard),
     same=sum(subset=="both_same"),changed=sum(subset=="both_changed"))]
print(overlap)
write_precise(overlap,file.path(out,"conway_pilot_pairs.tsv"))
write_precise(shared[subset %in% c("both_changed","hard_only")],file.path(out,"changed_positions.tsv.gz"))
saveRDS(shared[,.(spot,subset,ch=ch_full,left=left_full,span=span_full)],
        file.path(out,"placement_groups.rds"))

# 27e.3  Confirm strata and duplicates before using the retained profiles ----
# Endpoint duplication ignores strand. For profiles without the per-spot
# streams, derive all possible totals from the retained rows and block
# reports. Keep the recovery boundary explicit for every sample.
for (reference in names(profiles)) {
  folder <- profiles[[reference]]
  dir.create(file.path(out,reference),showWarnings=FALSE)
  available <- if (reference=="hard") study[step<2L] else study
  for (i in seq_len(nrow(available))) {
    r <- available[i]
    run <- r$run_accession
    basename <- file.path(folder,"read_meta",run)
    profile <- jsonlite::fromJSON(paste0(basename,"_complete.json"))
    assignments <- jsonlite::fromJSON(paste0(basename,"_blocks.json"))
    by_block <- as.data.table(assignments$byblock)
    by_block[,stratum:=.I-1L]
    path <- file.path(folder,"aligned",paste0(run,".parquet"))
    stopifnot(sha_file(path)==profile$sha256,profile$source_md5==r$md5,profile$gsm==r$gsm)
    supplied <- as.data.table(read_parquet(path))
    if (run==ip) {
      rebuilt <- readRDS(file.path(out,paste0(reference,"_IP.rds")))
      fragments <- rebuilt$hits[,!"spot"]
      for (k in names(supplied)) {
        if (!all(fragments[[k]]==supplied[[k]])) stop("Check pilot row ",which(fragments[[k]]!=supplied[[k]])[1L],k)
      }
      for (k in names(rebuilt$metrics)) stopifnot(rebuilt$metrics[[k]]==profile[[k]])
      for (k in names(by_block)) stopifnot(all(rebuilt$blocks[[k]]==by_block[[k]]))
      by_block <- rebuilt$blocks
      assignment <- "two mapper streams"
    } else {
      fragments <- supplied
      assignment <- "aligned fragments and block counts"
    }
    for (k in c("ch","left","span","forward","stratum")) set(fragments,j=k,value=as.integer(fragments[[k]]))
    duplicate <- duplicated(fragments,by=c("ch","left","span"))
    stopifnot(all(duplicate==fragments$duplicate),all(fragments$ch %in% 1:19),all(fragments$span>0L),
              all(fragments$left>=0L),all(fragments$stratum %in% 0:15))
    maximum <- limits$V2[match(paste0("chr",1:19),limits$V1)]
    stopifnot(all(fragments$left+fragments$span<=maximum[fragments$ch]))
    fragments[,mid:=left+(span-1L)%/%2L]
    stopifnot(all(by_block$auto==tabulate(fragments$stratum+1L,nbins=16L)),
       all(by_block$kept==tabulate(fragments$stratum[!duplicate]+1L,nbins=16L)),
       sum(by_block$mouse)==profile$mouse_only,sum(by_block$fly)==profile$fly_only,
       nrow(fragments)==profile$autosomes,sum(!duplicate)==profile$unique_endpoints,
       median(fragments$span)==profile$median_span)
    saveRDS(fragments,file.path(out,reference,paste0(r$gsm,".rds")))
    id <- paste(run,reference)
    library_blocks[[id]] <- cbind(reference,run,gsm=r$gsm,by_block)
    qc[[id]] <- data.table(reference,run,gsm=r$gsm,assignment,selected=profile$selected,
             used=profile$used,mouse_only=sum(by_block$mouse),fly_only=sum(by_block$fly),
             autosomes=nrow(fragments),unique_endpoints=sum(!duplicate),median_span=median(fragments$span),
             n_A=sum(by_block$auto[by_block$stratum%%2L==0L]),
             n_B=sum(by_block$auto[by_block$stratum%%2L==1L]),
             fly_min=min(by_block$fly),fly_max=max(by_block$fly))
    cat(reference,run,nrow(fragments),"mouse autosomal fragments,",sum(by_block$fly),"fly controls\n")
  }
}
write_precise(rbindlist(library_blocks,use.names=TRUE),file.path(out,"library_blocks.tsv"))
write_precise(rbindlist(qc),file.path(out,"assignment_totals.tsv"))
cat("Saved species-specific fragments and denominators in",out,"\n")
