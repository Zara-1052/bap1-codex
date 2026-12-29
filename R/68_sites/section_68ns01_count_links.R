# 68_sites/section_68ns01_count_links.R
# Can the laboratory and reference mice be compared at the very same CpGs?
# Unit: one mm10 CpG in a common 500 bp laboratory window, by pool or strand.
# Inputs: 01c lab counts, 45a tiles, 53e/g words and windows, 68b/d maps and counts.
# Outputs: 68_sites/linked/chr*.rds and tables/{held,panel,boundaries}.tsv.
# Working directory: research/R
# Rscript 68_sites/section_68ns01_count_links.R

source("68_sites/linked_counts.R")
folder <- "68_sites/linked"
for (path in c(folder,nano_site_tables)) dir.create(path,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
pools <- dna_pools()
cohorts <- c("young_control","young_mutant","adult_control","adult_mutant")

# 1. Rebuild the eight held-out offsets from each control split.
# A split of 00 denotes a selection that uses no age comparison.
held <- dplyr::bind_rows(lapply(c("00",age_screens),function(key) {
  offsets <- held_pools(key)-1L
  data.frame(split=key,cohort=rep(cohorts,each=ncol(offsets)),offset=as.vector(t(offsets)))
}))
print(cbind(held[held$split=="11",],sample=pools$sample_id[held$offset[held$split=="11"]+1L]))
write_precise(held,file.path(nano_site_tables,"held.tsv"))

# 2. For each window keep all contributing sites, including unmapped
# or low-depth positions. This lets us count the selection losses later.
link_counts <- function(chr) {
  w <- word_population(chr)
  tile <- w$windows
  starts <- tile$start
  lab <- common_dyads(chr)
  index <- w$sub
  site <- lab$pos[index]
  region <- w$region
  depth <- lab$depth[index,]
  calls <- array(0L,c(length(index),16L,4L),dimnames=list(NULL,pools$sample_id,c("M","H","total","C")))
  calls[,,"M"] <- lab$counts$mc[index,]
  calls[,,"H"] <- lab$counts$hmc[index,]
  calls[,,"total"] <- lab$counts$total[index,]
  calls[,,"C"] <- depth-calls[,,"total"]
  stopifnot(identical(lab$pos,w$grid),all(site%/%500L==starts[region]%/%500L),
            all(calls>=0),max(calls)<2^16,all(diff(site)>0))
  rm(lab)
  masks <- do.call(cbind,w$masks[paste0(nano_screens$group,nano_screens$split)])
  colnames(masks) <- nano_screens$mask
  tiles <- read_500(chr)
  hit <- match(starts,tiles$start)
  stopifnot(!anyNA(hit),!anyDuplicated(hit))
  gc_count <- tiles$gc[hit]
  rm(tiles)

  # 3. Record how often computing percentages directly in double precision
  # would change the screen at a threshold. Use the 45a single-precision
  # tile percentages for membership, as in the sequence study.
  means <- rowsum(100*calls[,,"total"]/depth,region,reorder=FALSE)/tile$n
  stored <- as.matrix(tile[paste0("total",0:15)])
  stopifnot(max(abs(means-stored))<1e-5)
  changes <- list()
  for (key in age_screens) {
    cols <- age_roles(as.integer(substr(key,1,1)),as.integer(substr(key,2,2)),pools)$screen
    contrast <- function(table) (table[,cols[3]]+table[,cols[4]]-table[,cols[1]]-table[,cols[2]])/2
    delta <- (means[,cols[3]]+means[,cols[4]])/2-(means[,cols[1]]+means[,cols[2]])/2
    saved <- contrast(stored)
    screens <- list(gain=delta>=20,loss=delta<= -20,stable=abs(delta)<=5)
    for (arm in names(screens)) {
      actual <- masks[,paste(arm,key,sep="_")]
      fresh <- screens[[arm]] & tile$wide
      j <- which(fresh!=actual)
      if (length(j)) {
        stopifnot(all(abs(abs(delta[j])-(if (arm=="stable") 5 else 20))<1e-5))
        changes[[paste(arm,key)]] <- data.frame(chrom=chr,start=starts[j],group=arm,split=key,
                        saved=saved[j],double=delta[j],member=actual[j],recut=fresh[j])
      }
    }
    flag <- function(g) masks[,paste(g,key,sep="_")]
    stopifnot(all(!flag("gain_both") | flag("gain")),!any(flag("gain_both") & flag("gain_neither")),
              !any(flag("gain_ac_loss") & flag("gain_ac")),!any(flag("loss_ac_loss") & flag("loss_ac")))
  }

  # 4. Each technical replicate supplies two strand records. Verify
  # eligibility at the mapped position before combining either mouse.
  map <- read_nano_map(chr)
  stopifnot(identical(map$pos10,w$grid),all(map$strand %in% -1:1),
            all((map$strand!=0)==(map$pos39>=0)),all(!map$visible | map$strand!=0))
  raw <- array(0L,c(length(index),4,2,7),dimnames=list(NULL,nano_ids,c("plus","minus"),nano_fields))
  for (j in 1:4) raw[,j,,] <- read_nano_count(chr,nano_ids[j])[index,,,drop=FALSE]
  stopifnot(!any(raw[!map$visible[index],,,]!=0L))
  minimum <- smallest_depth(raw[,,,1]+raw[,,,2]+raw[,,,3])
  modified <- raw[,,,1]+raw[,,,2]
  modified <- smallest_depth(modified[,c(1,3),]+modified[,c(2,4),])
  combined <- list(index=index,region=region,words=w$code,shift=w$shift,other=w$other_cg,
     masks=masks,lab=calls,start=starts,gc=gc_count,pos=site,pos39=map$pos39[index],
     visible=map$visible[index],full=map$full_visible[index],inverted=map$strand[index]<0,
     exact=map$strand[index]!=0,raw=raw,minimum=minimum,modified=modified)
  path <- file.path(folder,paste0(chr,".rds"))
  saveRDS(combined,path)
  cat(chr,length(starts),"windows,",length(site),"CpGs,",sum(minimum>=5),"pass depth five\n")
  list(summary=data.frame(chrom=chr,tiles=length(starts),dyads=length(index),min_depth=min(depth),
       max_depth=max(depth),bytes=file.size(path),sha256=digest::digest(file=path,algo="sha256")),
       changes=dplyr::bind_rows(changes))
}

# Inspect one chromosome with link_counts("chr14"), then linked_chrom("chr14").
parts <- parallel::mclapply(autosomes,link_counts,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(autosomes[bad[1]]," ",parts[[bad[1]]])
panel <- dplyr::bind_rows(lapply(parts,"[[","summary"))
boundaries <- dplyr::bind_rows(lapply(parts,"[[","changes"))
print(colSums(panel[2:3]))
print(boundaries)
write_precise(panel,file.path(nano_site_tables,"panel.tsv"))
write_precise(boundaries,file.path(nano_site_tables,"boundaries.tsv"))
cat("Saved the laboratory and nanopore count arrays in",folder,"\n")
