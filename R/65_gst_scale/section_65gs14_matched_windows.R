# 65_gst_scale/section_65gs14_matched_windows.R
# Do gain windows remain enriched after matching weak-evidence windows for control abundance?
# Unit    A February autosomal window or a held-out library.
# Inputs  Independent 65gs03 aligned ends, 65gs02 genomic order, February release.
# Outputs 65_gst_scale/tables/ read_selection.rds, matched_regions.tsv.gz,
#         matched_strata.tsv, read_heldout_libraries.tsv and read_heldout_contrasts.tsv.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_scale/section_65gs14_matched_windows.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_scale/signal_grid.R")
source("65_gst_runs/fragment_sets.R")
reads <- read_scale("read_windows.rds")
depth <- read_scale("read_sets.tsv")
lib <- gst_libraries()
path <- file.path(scale_tables,"bed/win_all_id.sorted.bed")
positions <- read.delim(path,header=FALSE,col.names=c("chrom","a","b","row"))
rng_seed <- 1L
np <- reticulate::import("numpy",convert=FALSE)
pd <- reticulate::import("pandas",convert=FALSE)

# 1. The independent analysis assigned controls after sorting by
# genomic location. The release is ordered by FDR. Rejoin full
# coordinates and take the original source row into the matching.
x <- reads[as.character(positions$row),]
annotation <- reticulate::py_to_r(pd$read_csv(table_file("feb"),sep="\t",quoting=3L,
                     usecols=c(key,"Conc_ctrl","Fold","FDR")))
lab <- annotation[positions$row+1L,]
stopifnot(all(positions$chrom==lab$seqnames),all(positions$a==lab$start-1L),all(positions$b==lab$end),
          identical(colnames(x),lib$track),identical(lib$track,depth$track))
sept <- lib$stage=="adult" & lib$batch=="250917"
control <- which(sept & lib$genotype=="ctrl")
mutant <- which(sept & lib$genotype=="mut")
eligible <- rowMeans(x[,sept])>=5
y <- sweep(x[,sept]+.5,2,depth$total[sept],"/")*1e6
y <- as.matrix(reticulate::py_to_r(np$log2(y)))
ctrl <- y[,lib$genotype[sept]=="ctrl"]
mut <- y[,lib$genotype[sept]=="mut"]
delta <- rowMeans(mut)-rowMeans(ctrl)
v_mut <- matrixStats::rowVars(mut)/ncol(mut)
v_ctrl <- matrixStats::rowVars(ctrl)/ncol(ctrl)
df <- (v_mut+v_ctrl)^2/(v_mut^2/(ncol(mut)-1L)+v_ctrl^2/(ncol(ctrl)-1L))
t <- delta/sqrt(v_mut+v_ctrl)
p <- 2*pt(-abs(t),df)
if (anyNA(p[eligible])) {print(head(positions[eligible & is.na(p),]));stop("Undefined eligible Welch test")}
q <- rep(NA_real_,nrow(x))
q[eligible] <- p.adjust(p[eligible],method="BH")

# 2. A uses the original fixed thresholds. B uses released calls
# from July and September. C and D were added later as alternative
# thresholds on September data, with D matching the first audit's
# 6,755 gains. Preserve both stages of selection and exclusions.
A_up <- eligible & p<.001 & delta>.5
A_down <- eligible & p<.001 & delta< -.5
A_ns <- eligible & p>.5
B_up <- lab$FDR<threshold & lab$Fold>0
B_down <- lab$FDR<threshold & lab$Fold<0
B_ns <- lab$FDR>=threshold
C_up <- eligible & q<threshold & delta>0
C_down <- eligible & q<threshold & delta<0
D_up <- rep(FALSE,nrow(x))
pool <- which(eligible & delta>0)
ordered <- pool[order(p[pool])]
D_up[head(ordered,6755L)] <- TRUE
print(c(first_in_D=p[ordered[1]],last_in_D=p[ordered[6755]],first_outside=p[ordered[6756]]))
print(c(A=sum(A_up),B=sum(B_up),C=sum(C_up),D=sum(D_up),common=sum(A_up & B_up)))

# 3. Sample controls without replacement within each of 50 control
# abundance quantiles. Despite a description of nearest matching,
# the actual comparator is a random draw in the same stratum. Visit
# the largest requesting strata first, retaining the source sort at
# tied counts. Advance a single NumPy generator through A, B, C, D.
rng <- np$random$default_rng(rng_seed)
matched <- function(name,target,background,level) {
  available <- target | background
  breaks <- unique(quantile(level[available],seq(0,1,length.out=51L),names=FALSE,type=7))
  bin <- rep(NA_integer_,length(target))
  bin[available] <- cut(level[available],breaks=breaks,labels=FALSE,include.lowest=TRUE)
  present <- unique(bin[target])
  need <- tabulate(match(bin[target],present),nbins=length(present))
  key <- reticulate::py_to_r(np$argsort(np$array(rev(need),dtype="int64"),kind="quicksort"))
  order <- length(need)-rev(as.integer(key))
  chosen <- integer()
  strata <- list()
  for (j in order) {
    k <- present[j]
    possible <- which(background & bin==k)
    size <- min(need[j],length(possible))
    draw <- as.integer(array_from_file(rng$choice(as.integer(length(possible)),size=as.integer(size),replace=FALSE)))+1L
    chosen <- c(chosen,possible[draw])
    strata[[length(strata)+1L]] <- data.frame(set=name,bin=k,need=need[j],n_available=length(possible),n_drawn=size)
  }
  stopifnot(!anyDuplicated(chosen),all(background[chosen]))
  list(mask=seq_along(target) %in% chosen,assignment=bin,order=positions$row[chosen],
       strata=bind_rows(strata))
}
ctrl_mean <- rowMeans(x[,control])
base <- as.numeric(reticulate::py_to_r(np$log2(ctrl_mean+.5)))
draws <- list(A=matched("A",A_up,A_ns,base),B=matched("B",B_up,B_ns,lab$Conc_ctrl),
              C=matched("C",C_up,A_ns,base),D=matched("D",D_up,A_ns,base))
groups <- data.frame(C_up,C_down,C_matchedNS=draws$C$mask,D_up,D_matchedNS=draws$D$mask,
     A_up,A_down,A_matchedNS=draws$A$mask,B_up,B_down,B_matchedNS=draws$B$mask)
print(colSums(groups))
print(c(A_gain=median(ctrl_mean[A_up]),A_control=median(ctrl_mean[draws$A$mask]),
        B_gain=median(lab$Conc_ctrl[B_up]),B_control=median(lab$Conc_ctrl[draws$B$mask])))
write_precise(bind_rows(lapply(draws,"[[","strata")),file.path(scale_tables,"matched_strata.tsv"))
write_precise(data.frame(positions,groups),file.path(scale_tables,"matched_regions.tsv.gz"))
saveRDS(list(positions=positions,groups=groups,A_ns=A_ns,B_ns=B_ns,draws=draws,eligible=eligible,
        delta=delta,p=p,q=q,df=df,t=t,base=base,lab_conc=lab$Conc_ctrl),
        file.path(scale_tables,"read_selection.rds"))

# 4. Divide each set's assigned reads by all window assignments.
# The NS aggregate is instead relative to all autosomal read ends.
# In the reported range check, equality at the edge is overlap.
count <- colSums(x)
table <- data.frame(track=lib$track,grp=paste(lib$stage,lib$batch,sep="_"),genotype=lib$genotype,
          frip_all_windows=log2(count/depth$total),row.names=NULL)
for (name in names(groups)) {
  table[[paste0("E_",name)]] <- log2(colSums(x[groups[[name]],,drop=FALSE])/count)
}
table$NS_aggregate_share <- log2(colSums(x[B_ns,])/depth$total)
fields <- c(paste0("E_",names(groups)),"frip_all_windows","NS_aggregate_share")
contrasts <- lapply(split(table,table$grp),function(d) {
  ctrl <- d$genotype=="ctrl"
  mut <- d$genotype=="mut"
  row <- data.frame(grp=d$grp[1],n_ctrl=sum(ctrl),n_mut=sum(mut))
  for (field in fields) {
    a <- d[[field]][ctrl]
    b <- d[[field]][mut]
    row[[field]] <- mean(b)-mean(a)
    row[[paste0(field,"_disjoint")]] <- min(b)>max(a) || max(b)<min(a)
  }
  row
})
summary <- bind_rows(contrasts)
print(summary[,c("grp",fields)])
write_precise(table,file.path(scale_tables,"read_heldout_libraries.tsv"))
write_precise(summary,file.path(scale_tables,"read_heldout_contrasts.tsv"))
cat("Saved the four matched studies and all assignment identities in",scale_tables,"\n")
