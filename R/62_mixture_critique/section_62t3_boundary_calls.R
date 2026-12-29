# 62_mixture_critique/section_62t3_boundary_calls.R
# Can the compact screen round a genuine gain or matching bin across its cutoff?
# Unit    A control-only decision in a 500 bp window, under a specific screen.
# Inputs  01c raw integer counts, 45a and 55f grid, 62t held-out plan and screen memberships.
# Outputs 62_mixture_critique/tables/rescreen_boundary*.tsv and rescreen_candidates.rds.
# From research/R in mariner_env run   Rscript 62_mixture_critique/section_62t3_boundary_calls.R

suppressPackageStartupMessages(library(dplyr))
source("shared/dyad_counts.R")
source("62_mixture_critique/pool_rescreen.R")
collections <- "55_regulatory/collections"
plan <- read.delim(file.path(out,"rescreen_pools.tsv"))
matches <- readRDS(file.path(out,"rescreen_matches.rds"))
grid <- readRDS(file.path(out,"rescreen_grid.rds"))
x <- pool_windows(collections)
x$KR <- grid$KR
x$Ac <- grid$Ac
stopifnot(identical(x$chrom,grid$chrom),all(x$start==grid$start))
controls <- c(1:4,9:12)
fraction <- reticulate::import("fractions",convert=FALSE)$Fraction

# 1. A single-precision percentage in [0,100] is within 0.000005 points
# of its source. For a difference of means use twice that search radius.
# The radius only identifies candidates for integer arithmetic. It does
# not relax any screen or bin threshold.
near_edge <- function(x,width) abs(x-round(x/width)*width)<=5e-6 & x>0
candidates <- list()
for (name in names(matches)) {
  job <- plan[match(name,plan$screen),]
  early <- c(job$early_F,job$early_M)
  adults <- na.omit(c(job$adult_first,job$adult_second))
  selection <- pool_screen(x,early,adults)
  stopifnot(identical(selection$gain,matches[[name]]$gain))
  edge <- which(abs(selection$change-20)<=1e-5)
  bins <- with(selection$levels,near_edge(T12,10) | near_edge(Tadult,10) |
                                  near_edge(H12,5) | near_edge(Hadult,5))
  near <- selection$index[bins]
  ii <- union(edge,near)
  if (length(ii)) candidates[[name]] <- data.frame(screen=name,index=ii,
    near_gain=ii %in% edge,near_bin=ii %in% near,stored_change=selection$change[ii])
  cat(name,length(edge),"near gain,",length(near),"near bin\n")
}
cases <- bind_rows(candidates)
grid_row <- sort(unique(cases$index))
saveRDS(cases,file.path(out,"rescreen_candidates.rds"))
cat(nrow(cases),"candidate decisions in",length(grid_row),"distinct windows\n")

# 2. Trace candidate windows back to each common CpG and pool. Sum
# percentages with equal dyad weights under exactly the same masks.
recover_controls <- function(chr) {
  ii <- grid_row[x$chrom[grid_row]==chr]
  if (!length(ii)) return(NULL)
  d <- common_dyads(chr)
  id <- match(d$pos%/%500L*500L,x$start[ii])
  take <- which(!is.na(id))
  stopifnot(all(tabulate(id[take],length(ii))==x$n[ii]))
  bind_rows(lapply(controls,function(pool) data.frame(index=ii[id[take]],chrom=chr,
    start=x$start[ii[id[take]]],pos0=d$pos[take],pool,
    total=d$counts$total[take,pool],hmc=d$counts$hmc[take,pool],depth=d$depth[take,pool])))
}
calls <- bind_rows(lapply(autosomes,recover_controls))
write_precise(calls,file.path(out,"rescreen_boundary_counts.tsv"))
print(head(calls))
stopifnot(all(calls$depth>0),!anyDuplicated(calls[c("chrom","pos0","pool")]))

# 3. Use the standard-library Fraction type only for exact rational
# arithmetic. Compare (adult minus P12) directly with 20 percentage
# points, including equality. A boundary belongs to the higher bin.
decimal <- function(x) reticulate::py_to_r(x$'__float__'())
site_means <- function(z,mark) {
  terms <- Map(function(a,b) fraction(as.integer(a),as.integer(b)),z[[mark]],z$depth)
  100L*Reduce("+",terms)/length(terms)
}
record <- function(case) {
  j <- case$index
  screen <- plan[match(case$screen,plan$screen),]
  early <- c(screen$early_F,screen$early_M)
  adult <- na.omit(c(screen$adult_first,screen$adult_second))
  z <- calls[calls$index==j,]
  pool_mean <- function(ids,mark) {
    v <- z[z$pool %in% ids,]
    stopifnot(nrow(v)==length(ids)*x$n[j])
    exact <- site_means(v,mark)
    stored <- screen_levels(x[j,],mark,ids)
    stopifnot(abs(decimal(exact)-stored)<5e-6)
    exact
  }
  t12 <- pool_mean(early,"total")
  late <- pool_mean(adult,"total")
  h12 <- pool_mean(early,"hmc")
  hlate <- pool_mean(adult,"hmc")
  change <- late-t12
  gain <- reticulate::py_to_r(change$'__ge__'(20L))
  bin <- function(x,width) reticulate::py_to_r((x/width)$'__floor__'())
  stored <- c(screen_levels(x[j,],"total",early),screen_levels(x[j,],"total",adult),
              screen_levels(x[j,],"hmc",early),screen_levels(x[j,],"hmc",adult))
  original <- floor(stored/c(10,10,5,5))
  exact <- c(bin(t12,10L),bin(late,10L),bin(h12,5L),bin(hlate,5L))
  names(original) <- paste0("stored_",c("T12","Tadult","H12","Hadult"))
  names(exact) <- c("T12","Tadult","H12","Hadult")
  data.frame(case,x[j,c("chrom","start","n","KR","Ac")],change=decimal(change),
    fraction=reticulate::py_str(change),original_gain=case$stored_change>=20,count_gain=gain,
    gain_changed=(case$stored_change>=20)!=gain,
    bin_changed=any(original!=exact),t(original),t(exact),row.names=NULL)
}
boundary <- bind_rows(lapply(seq_len(nrow(cases)),function(i) record(cases[i,])))
print(table(gain_changed=boundary$gain_changed,bin_changed=boundary$bin_changed))
print(head(boundary %>% filter(gain_changed | bin_changed)))
write_precise(boundary,file.path(out,"rescreen_boundary.tsv"))
cat("Saved all boundary decisions and integer inputs in",out,"\n")
