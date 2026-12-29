# 74_tet_reads/section_74e_recount_late_sites.R
# Can we recover the late-site response by a different route through the counts?
# Unit: an individual reference CpG in a PC-late core or flank.
# Inputs: 69h count archives, 70b raw tracks, 71c anchors and 74d contrasts.
# Outputs: 74_tet_reads/tables/{direct_checks,independent_channels}.tsv
# Working directory: research/R
# Rscript 74_tet_reads/section_74e_recount_late_sites.R

suppressPackageStartupMessages(library(dplyr))
source("71_purkinje_sites/region_means.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
root <- Sys.getenv("BAP1_PURKINJE",file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),
                                           "retained/tet_reference/full"))
out <- "74_tet_reads/tables"
chromosomes <- paste0("chr",1:19)
late <- pc_elements() %>% filter(source=="pc",category=="late")
# This time all BS channels precede all OxBS channels.
runs <- paste0("SRR13665",c(300L,297L,298L,299L,291L,292L))

# 1. Find each core or flank directly for every reference base.
# The difference in cumulative starts and ends is positive inside
# the union. A flank loses any position used in a core.
recount <- function(chr) {
  profile <- pc_dna(chr)
  p <- profile$pos
  centers <- sort(late$center[late$chrom==chr])
  inside <- function(a,b) findInterval(p,centers+a)>findInterval(p,centers+b)
  core <- inside(-200L,201L)
  flank <- (inside(-2000L,-500L) | inside(501L,2001L)) & !core
  positions <- which(core | flank)
  strand <- rep(2L*positions,each=2L)-c(1L,0L)
  records <- list(core=which(core[positions]),flank=which(flank[positions]))

  # 2. Measure the other strand for each P7 adjustment. Density
  # uses reference bases, including dyads outside these windows.
  opposite <- function(mark) as.vector(t(profile$raw[positions,2:1,"p7",mark]))
  m <- opposite("m")
  s <- float32(m+opposite("h"))
  count <- findInterval(p[positions]+100L,p)-findInterval(p[positions]-100L,p,left.open=TRUE)
  state <- data.frame(density=rep(findInterval(count,c(3,6,10)),each=2L),
            m=findInterval(m,c(.15,.5,.85)),s=findInterval(s,c(.15,.5,.85)))
  inputs <- lapply(runs,function(run) {
    path <- file.path(root,run,paste0(chr,".npz"))
    calls <- read_npz(path,c("r1","r2"))
    lapply(calls,function(x) x[strand, ,drop=FALSE])
  })
  results <- bins <- list()
  for (mode in c("r1","r1_or_r2")) {
    measurements <- lapply(inputs,function(x) {
      use_r2 <- mode=="r1_or_r2" & rowSums(x$r1)==0
      cbind(n=ifelse(use_r2,rowSums(x$r2),rowSums(x$r1)),
            C=ifelse(use_r2,x$r2[,2],x$r1[,2]))
    })
    n <- do.call(cbind,lapply(measurements,function(x) x[,1]))
    C <- do.call(cbind,lapply(measurements,function(x) x[,2]))
    for (window in names(records)) {
      # 3. Make one dyad fraction per sample only where all six
      # assays have coverage. Retain individual values for inspection.
      j <- records[[window]]*2L
      total <- n[j, ]+n[j-1L, ]
      modified <- C[j, ]+C[j-1L, ]
      joint <- rowSums(total>0)==6L
      rate <- modified[joint, ,drop=FALSE]/total[joint, ,drop=FALSE]
      colnames(rate) <- runs
      key <- paste(mode,window)
      results[[key]] <- data.frame(mode,window,chr,pos=p[positions[j[joint]%/%2L]],rate)

      # 4. The broader estimate groups observed strands across all
      # autosomes by density, P7 M and P7 S. Keep C and n separate.
      k <- sort(c(j,j-1L))
      k <- k[complete.cases(state[k, ])]
      values <- cbind(C[k, ],n[k, ])
      colnames(values) <- paste0(rep(c("C","N"),each=6),1:6)
      bins[[key]] <- data.frame(state[k, ],values) %>%
          group_by(density,m,s) %>% summarise(across(everything(),sum),.groups="drop") %>%
          mutate(mode=mode,window=window)
    }
  }
  cat(chr,sum(core),sum(flank),"dyads before testing observed coverage\n")
  list(rates=bind_rows(results),bins=bind_rows(bins))
}
parts <- parallel::mclapply(chromosomes,recount,mc.cores=workers,mc.preschedule=FALSE)
if (!all(vapply(parts,is.list,TRUE))) stop("Inspect chromosome recount output")
rates <- bind_rows(lapply(parts,"[[","rates"))
print(head(rates))
bins <- bind_rows(lapply(parts,"[[","bins")) %>%
        group_by(mode,window,density,m,s) %>% summarise(across(everything(),sum),.groups="drop")

# 5. Each shared cell receives mass inversely proportional to the
# sum of reciprocal run counts. Give both WT controls equal weight.
matched_rate <- function(z) {
  n <- as.matrix(z[paste0("N",1:6)])
  C <- as.matrix(z[paste0("C",1:6)])
  common <- rowSums(n>0)==6
  mass <- 1/rowSums(1/n[common, ])
  colSums(mass*C[common, ]/n[common, ])/sum(mass)
}
estimates <- list()
for (policy in c("r1","r1_or_r2")) for (win in c("core","flank")) {
  same <- filter(rates,mode==policy,window==win)
  grouped <- filter(bins,mode==policy,window==win)
  estimates[[paste(policy,win)]] <- data.frame(mode=policy,window=win,
          support=c("dyad6","p7_none"),rbind(colMeans(same[runs]),unname(matched_rate(grouped))),
          row.names=NULL)
}
channel <- bind_rows(estimates)
print(channel)
write_precise(channel,file.path(out,"independent_channels.tsv"))
delta <- channel %>% transmute(mode,window,support,
       s=100*(SRR13665300-(SRR13665297+SRR13665298)/2),
       m=100*(SRR13665299-(SRR13665291+SRR13665292)/2),h=s-m) %>%
       tidyr::pivot_longer(c(m,s,h),names_to="mark",values_to="recomputed")

# 6. Only now look up the corresponding 74d estimates.
summary <- data.table::fread(file.path(out,"direct_contrasts.tsv.gz"),data.table=FALSE,na.strings="NA")
reported <- summary %>% filter(group=="pc_late",subtract=="none",contrast=="vs_mean",
            mode %in% c("r1","r1_or_r2"),window %in% c("core","flank"),
            support %in% c("dyad6","p7_none"),mark %in% c("m","s","h")) %>%
            select(mode,window,support,mark,reported=value)
checks <- full_join(reported,delta,by=c("mode","window","support","mark"),relationship="one-to-one") %>%
      mutate(error=abs(recomputed-reported))
print(checks)
write_precise(checks,file.path(out,"direct_checks.tsv"))
stopifnot(nrow(checks)==24L,max(checks$error)<1e-6)
cat("Recounted",nrow(checks),"contrasts in",out,"\n")
