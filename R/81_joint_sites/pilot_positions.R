# 81_joint_sites/pilot_positions.R
# Positions are the observed C or complementary G on the forward mm10
# axis. Pilot and combined tracks in this section use exactly that axis.
source("81_joint_sites/selected_panel.R")
source("66_noncg/pilot_sites.R")
# The mutant order in this study differs from the 66d2 file listing.
pilot_ids <- c("ctrl_3139","ctrl_3200","mut_3391","mut_3201")
pilot_pairs <- list("02"=c(1L,3L),"13"=c(2L,4L),"03"=c(1L,4L),
                    "12"=c(2L,3L),"0123"=1:4)
pilot_codes <- list(CAC=1L,CC=4:7)
pilot_directory <- file.path(joint_root,"pilot")
stopifnot(identical(context_labels[c(2L,5:8)],c("CAC","CCA","CCC","CCG","CCT")))

# Keep only calls that have the right context and occur in both deep
# group tracks. The columns record individual males, not pool means.
map_mice <- function(chr,method,context,positions) {
  values <- matrix(NA_real_,length(positions),4L,dimnames=list(NULL,pilot_ids))
  for (j in seq_along(pilot_ids)) {
    key <- paste(method,pilot_ids[j],sep="_")
    track <- read_pilot_sites(chr,key)
    keep <- which(track$c %in% pilot_codes[[context]])
    pos <- track$p[keep]
    stopifnot(!is.unsorted(pos,strictly=TRUE))
    i <- findInterval(pos,positions)
    valid <- i>0 & positions[pmax(i,1L)]==pos
    values[i[valid],j] <- track$v[keep[valid]]
  }
  values
}
# Every requested mouse must have an observed percentage at a selected
# position. Sums are retained here, including zeros in empty bands.
# Site-weighted and equal-region estimates will divide by n differently.
pilot_bands <- function(regions,arms,deep,values,method,context,key) {
  j <- pilot_pairs[[key]]
  keep <- Reduce("&",lapply(j,function(k) is.finite(values[,k])))
  pos <- deep$p[keep]
  stopifnot(length(pos)>0L,!is.unsorted(pos,strictly=TRUE))
  selected <- dyad_index(pos,arms)
  frame <- data.frame(row=rep(regions$row,length(main_bands)),zone=rep(main_bands,each=nrow(regions)),
                      context,method,pair=key,n=selected$n)
  for (k in j) frame[[pilot_ids[k]]] <- measure_arms(values[keep,k],selected$edges)
  for (group in c("ctrl","mut"))
    frame[[paste0("deep_",group)]] <- measure_arms(deep[[group]][keep],selected$edges)
  metadata <- data.frame(chrom=regions$chrom[1],context,method,pair=key,n=length(pos),
      sha256=digest::digest(writeBin(as.integer(pos),raw(),size=4L,endian="little"),
                            algo="sha256",serialize=FALSE))
  list(frame=frame,metadata=metadata)
}
pilot_chromosome <- function(chr,panel,folder) {
  regions <- panel[panel$chrom==chr, ]
  bounds <- do.call(rbind,lapply(main_bands,function(band) discord_arms(regions,band)))
  records <- positions <- list()
  for (context in names(pilot_codes)) {
    path <- file.path(joint_root,"noncg",paste0(chr,".h5"))
    deep <- lapply(c("p","ctrl","mut"),function(k) read_h5(path,paste(context,k,sep="/")))
    names(deep) <- c("p","ctrl","mut")
    stopifnot(!is.unsorted(deep$p,strictly=TRUE),all(is.finite(deep$ctrl)),all(is.finite(deep$mut)))
    for (method in c("emseq","wgbs")) {
      y <- map_mice(chr,method,context,deep$p)
      for (pair in names(pilot_pairs)) {
        id <- paste(method,context,pair)
        score <- pilot_bands(regions,bounds,deep,y,method,context,pair)
        records[[id]] <- score$frame
        positions[[id]] <- score$metadata
      }
    }
  }
  order <- unlist(lapply(c("emseq","wgbs"),function(m)
    unlist(lapply(names(pilot_codes),function(c) paste(m,c,names(pilot_pairs))))))
  result <- dplyr::bind_rows(records[order])
  stopifnot(nrow(result)==nrow(regions)*length(main_bands)*length(order))
  saveRDS(result,file.path(folder,paste0(chr,".rds")))
  cat(chr,nrow(result),"rows for",nrow(regions),"selected intervals\n")
  dplyr::bind_rows(positions[order])
}
