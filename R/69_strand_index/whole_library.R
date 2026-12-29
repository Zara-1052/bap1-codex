# 69_strand_index/whole_library.R
# One file per run and chromosome, with seven separately stored
# count definitions. Each dyad has two consecutive rows (+ then -).
source("69_strand_index/pack_observations.R")
source("70_purkinje/strand_profiles.R")
pc_runs <- paste0("SRR13665",c(299,300,291,297,292,298))
pc_channels <- c("tkOx","tkBs","wt1Ox","wt1Bs","wt2Ox","wt2Bs")
pc_policies <- c("r1","r2","r1_single","r2_single","r1_allpaired","r1_first","r1_last")
pc_count_root <- function() Sys.getenv("BAP1_PURKINJE",file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/tet_reference/full"))
pc_file <- function(chr,run,root=pc_count_root()) file.path(root,run,paste0(chr,".npz"))

# In the either-mate sensitivity replace empty first-mate *strands*
# with the corresponding second-mate counts. Never add read pairs.
prefer_first_mate <- function(r1,r2) {
  missing <- rowSums(r1)==0
  r1[missing, ] <- r2[missing, ,drop=FALSE]
  r1
}
# The mapping log supplies the denominator before deduplication.
# The retained counts alone cannot recover rejected read placements.
alignment_totals <- function(directory,run) {
  file <- file.path(directory,paste0("stream_",substring(run,nchar(run)-2L),".log"))
  lines <- readLines(file,warn=FALSE)
  stopifnot(any(grepl("^exit 0 ",lines)))
  matched <- grep(paste0("^",run," mate [12] [0-9]+ spots "),lines,value=TRUE)
  stopifnot(length(matched)==2L)
  fields <- do.call(rbind,strsplit(matched," ",fixed=TRUE))
  data.frame(run,mate=as.integer(fields[,3]),spots=as.numeric(fields[,4]),
      no_N=as.numeric(fields[,6]),centered=as.numeric(fields[,8]),
      exact=as.numeric(fields[,10]),paired=as.numeric(fields[,12]))
}
# Compare a raw read fraction with a published estimate on its own
# strand and with the other strand at exactly the same reference CpG.
# Match only complete dyads in the relevant reference channel.
strand_check <- function(a,values,reference,channel,mate) {
  totals <- rowSums(a)
  m <- values[,,reference,"m"]
  expected <- if (channel=="m") m else float32(m+values[,,reference,"h"])
  measured <- totals>0 & rep(complete.cases(expected),each=2L)
  freq <- a[measured,2]/totals[measured]
  same <- as.vector(t(expected))[measured]
  opposite <- as.vector(t(expected[,2:1]))[measured]
  # The archived estimate alone used a single-precision reduction.
  # Save its native R counterpart as well as the recorded precision.
  np <- reticulate::import("numpy",convert=FALSE)
  total32 <- reticulate::py_to_r(np$sum(np$array(same,dtype="float32"))$item())
  data.frame(mate,reference,channel,n=length(freq),same_mad=mean(abs(same-freq)),
     opp_mad=mean(abs(opposite-freq)),raw_mean=mean(freq),
     estimate=float32(total32/length(freq)),full_precision=mean(same),
     same_r=cor(freq,same),opp_r=cor(freq,opposite))
}
