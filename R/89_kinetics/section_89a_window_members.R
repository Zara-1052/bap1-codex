# 89_kinetics/section_89a_window_members.R
# Where did control DNA lose or gain modification between P12 and adulthood?
# Unit of observation is a 500 bp mm10 tile by DNA library and assignment.
# Inputs from 45a, f and h are tiles, libraries, annotations and base profiles.
# Outputs in 89_kinetics/tables are members.rds, window_counts.tsv.gz,
# composition_chrom.tsv.gz, composition_pools.tsv, adult_bins.tsv and example_window files.
# Working directory is research/R
# Rscript 89_kinetics/section_89a_window_members.R

suppressPackageStartupMessages(library(dplyr))
source("89_kinetics/window_sets.R")
source("shared/precision.R")
source("shared/dyad_counts.R")
data.table::setDTthreads(1L)
tables <- "89_kinetics/tables"
dir.create(tables, recursive=TRUE, showWarnings=FALSE)
pools <- read.delim("45_acquisition/tables/libraries.tsv")
autosomes <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
inspect_chr <- "chr19"
early <- 1L
late <- 1L
stopifnot(identical(pools$offset,0:15), !anyDuplicated(pools$sample_id))

# 1. Chromatin profiles require a clean 4 kb neighborhood. Section 45a
# excludes gaps, Cre and artifacts around each 500 bp tile. Keep at least
# five CpGs covered in every library. Split the controls before looking at
# age change. The four discovery pools never enter this assignment's fit.
example <- region_table(inspect_chr, include_depth=TRUE)
roles <- age_roles(early, late, pools)
print(pools[roles$screen, ])
print(pools[as.vector(t(roles$test)), ])
screen <- age_screen(example, roles)
losing <- screen$delta_total <= -20
lower_ac <- example$ac_d < -.5 & example$ac_pool >= 10
first <- which(losing & lower_ac)[1]
print(cbind(example[first,c("chrom","start","n","n5","ac_pool","ac_d")],screen[first, ]))

# 2. Follow one window back to classified read counts. Every CpG contributes
# one percentage. Depth can differ across its 16 libraries. The numerator
# for the screen includes modified calls of unresolved type.
dyads <- common_dyads(inspect_chr, pools)
left <- example$start[first]
sites <- which(dyads$pos >= left & dyads$pos < left + 500)
stopifnot(length(sites) == example$n[first])
window_sites <- bind_rows(lapply(seq_len(nrow(pools)),function(i) {
  data.frame(chrom=inspect_chr,start=left,position=dyads$pos[sites],offset=i-1L,
    id=pools$sample_id[i],depth=dyads$depth[sites,i],
    M=dyads$counts$mc[sites,i],H=dyads$counts$hmc[sites,i],modified=dyads$counts$total[sites,i])
}))
window_means <- window_sites %>%
  group_by(offset,id) %>%
  summarise(n=n(),mc=mean(100*M/depth),hmc=mean(100*H/depth),
            total=mean(100*modified/depth),mean_depth=mean(depth),.groups="drop") %>%
  mutate(role=case_when((offset+1L) %in% roles$screen ~ "screen",
                        (offset+1L) %in% roles$test ~ "evaluate", TRUE ~ "unused"))
print(window_sites %>% filter(offset==roles$test[4,1]-1L))
print(window_means)
for (field in c("mc","hmc","total")) {
  recorded <- unlist(example[first,paste0(field,pools$offset)],use.names=FALSE)
  stopifnot(all(float32(window_means[[field]]) == recorded))
}
write_precise(window_sites,file.path(tables,"example_window_sites.tsv"))
write_precise(window_means,file.path(tables,"example_window_means.tsv"))

# 3. Keep genomic starts even for an age group with no qualifying windows.
# The 500 bp width makes each start unique within its chromosome. A run
# separated from the next member by over 500 bp starts a new block.
# Sum the percentages here. Each library mean in step 5 divides by windows.
measure_set <- function(x, members, measurements, direction, e, a, offsets) {
  ids <- members[[direction]]
  starts <- lapply(ids, function(i) x$start[i])
  header <- data.frame(chrom=x$chrom[1],early=e,late=a,direction,
    selection=names(ids),n=lengths(ids),dyads=vapply(ids,function(i) sum(x$n[i]),0),
    blocks=vapply(starts,function(z) if(length(z)) 1+sum(diff(z)>500L) else 0,0),
    row.names=NULL)
  rows <- lapply(which(header$n>0),function(j) {
    selected <- ids[[j]]
    sums <- lapply(measurements,function(y) colSums(y[selected,,drop=FALSE]))
    data.frame(header[rep(j,length(offsets)), ],offset=offsets,sums,row.names=NULL)
  })
  list(counts=header,measurements=bind_rows(rows),starts=starts)
}

# 4. Evaluate both signs, each threshold, age band, quality rule and
# chromatin subset. The four peak-only masks never use the age screen.
one_assignment <- function(x,e,a,marks) {
  roles <- age_roles(e,a,pools)
  offsets <- as.vector(t(roles$test)) - 1L
  screen <- age_screen(x,roles)
  measurements <- window_chemistry(x,offsets)
  members <- list(gain=age_sets(x,screen,"gain",marks),
                  loss=age_sets(x,screen,"loss",marks),by_mean=peak_sets(x))
  result <- lapply(setNames(names(members),names(members)),function(direction)
    measure_set(x,members,measurements,direction,e,a,offsets))
  boundary <- data.frame(chrom=x$chrom,start=x$start,early=e,late=a,screen) %>%
    filter(abs(delta_total) >= 20, floor(adult_mean/10) != floor(adult_total/10))
  attr(result,"boundary") <- boundary
  result
}
one_chromosome <- function(chr) {
  x <- region_table(chr,include_depth=TRUE)
  stopifnot(all(x$wide & x$clean & x$n >= 5),all(diff(x$start)>0),all(x$start %% 500 == 0))
  marks <- chromatin_filters(x)
  result <- list()
  for (i in seq_len(nrow(age_folds))) {
    e <- age_folds$early[i]
    a <- age_folds$late[i]
    result[[paste0(e,a)]] <- one_assignment(x,e,a,marks)
  }
  cat(chr,nrow(x),"eligible tiles\n")
  result
}
parts <- parallel::mclapply(autosomes,one_chromosome,mc.cores=workers,mc.preschedule=FALSE)
names(parts) <- autosomes
failed <- which(!vapply(parts,is.list,TRUE))
if(length(failed)) stop(autosomes[failed[1]]," ",parts[[failed[1]]])
members <- lapply(parts,function(chr) lapply(chr,function(group) lapply(group,"[[","starts")))
stopifnot(left %in% members[[inspect_chr]][[paste0(early,late)]]$loss$ac_down)
saveRDS(members,file.path(tables,"members.rds"))
records <- unlist(parts,recursive=FALSE)
at_boundaries <- bind_rows(lapply(records,attr,"boundary"))
print(at_boundaries,digits=14)
write_precise(at_boundaries,file.path(tables,"adult_bins.tsv"))
sets <- unlist(records,recursive=FALSE)
window_counts <- bind_rows(lapply(sets,"[[","counts"))
chromosomes <- bind_rows(lapply(sets,"[[","measurements"))
cat(sum(window_counts$n==0),"empty chromosome groups retained in window_counts\n")
write_precise(window_counts,file.path(tables,"window_counts.tsv.gz"))
write_precise(chromosomes,file.path(tables,"composition_chrom.tsv.gz"))

# 5. Combine chromosomes in proportion to the numbers of qualifying windows.
# Membership stays fixed for each discovery assignment across its eight
# evaluation pools. Overlaps between assignments do not increase sample size.
main <- chromosomes %>%
  filter(selection=="at_least_20") %>%
  group_by(direction,early,late,offset) %>%
  summarise(across(c(mc,hmc,total,unresolved,mean_depth), ~sum(.x)/sum(n)),
            n=sum(n),.groups="drop") %>%
  left_join(select(pools,offset,id=sample_id),by="offset",relationship="many-to-one")
stopifnot(!anyNA(main$id))
print(main %>% filter(direction=="loss",early==1,late==1))
print(main %>% group_by(direction) %>% summarise(minimum=min(n),maximum=max(n)))
write_precise(main,file.path(tables,"composition_pools.tsv"))
cat(nrow(chromosomes),"chromosome and library rows saved under",tables,"\n")
