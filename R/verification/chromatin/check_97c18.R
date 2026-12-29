source("verification/chromatin/discussion/check_display.R")

source("shared/formats.R")
file <- "/data2/codex/work/retained/contacts/context25.parquet"
fields <- c("chrom","start","end","ncg","all_CAC_n","adult_ub_response","adult_k36me2_meanrank",
    "adult_k36me2_baseline","adult_k36me2_response","adult_total_response","all_CAC_diff")
old <- as.data.table(read_parquet(file,columns=fields))
d <- read_source(file.path(tables,"k36_windows.tsv.gz"))
# Assign the published right-closed bins in the source language,
# then compare every identity and rank with the independent R cuts.
pd <- reticulate::import("pandas",convert=FALSE)
fifths <- function(x) as.integer(array_from_file(pd$qcut(pd$Series(x),5L,labels=FALSE)$to_numpy()))+1L
y <- old[,.(chrom,start,end,ncg,all_CAC_n,ub=adult_ub_response,control=adult_k36me2_baseline,
            shift=adult_k36me2_response,pooled=adult_k36me2_meanrank,adult_total_response,all_CAC_diff)]
y[,u:=fifths(ub)]
y[,k_pooled:=fifths(pooled)]
y[,k_control:=fifths(control)]
y[,k_shift:=fifths(shift)]
compare_tables("97c18_windows",d,y,c("chrom","start"),c("ub","control","shift","pooled",
       "adult_total_response","all_CAC_diff"),atol=5e-14,thresholds=list(adult_total_response=c(-1,0,1),all_CAC_diff=c(-1,0,1)))
stopifnot(sum(!is.finite(d$all_CAC_diff))==4)
original <- function(tag) read_source(file.path("../investigations/contacts/results",paste0("k36_",tag,".tsv")))
grid <- fresh("k36_cells")
effects <- fresh("k36_interaction")
# Same ten-significant-digit tolerances as 34v. Counts exact,
# 1e-12 on bin means and 1e-11 for nested chromosome reductions.
b <- original("grid")[spec %in% effects$spec & outcome %in% effects$outcome]
cols <- intersect(names(grid),names(b))
compare_tables("97c18_cells",grid[,..cols],b[,..cols],c("spec","outcome","k","u"),
     "mean",atol=1e-12,rtol=5e-10,thresholds=list(mean=0))
r <- original("effects")[spec %in% effects$spec & outcome %in% effects$outcome]
cols <- intersect(names(effects),names(r))
compare_tables("97c18_effects",effects[,..cols],r[,..cols],c("spec","outcome"),setdiff(cols,c("spec","outcome")),
    atol=1e-11,rtol=5e-10,thresholds=list(difference=0,chrom_low=0,chrom_high=0))
cg <- grid[spec=="pooled" & u==5 & outcome=="adult_total_response"]
ca <- grid[spec=="pooled" & u==5 & outcome=="all_CAC_diff"]
stopifnot(all(cg[k %in% c(1,5),count]==ca[k %in% c(1,5),count]))
fit <- effects[outcome=="adult_total_response"]
pp <- "percentage points"
w <- "k36_windows.tsv.gz"
p <- "k36_cells.tsv"
m <- "k36_interaction.tsv"
cells <- list(
 claim("K12","eligible CG bins","87,797",nrow(d),-1,w,"bins","87,793 also have at least 50 shared CAC sites."),
 claim("K12","width","25 kb",unique(d$end-d$start)/1000,-1,w,"kb",target=25),
 claim("K14","highest ub fifth","highest quintile",max(d$u),-1,w,"quintile",target=5),
 claim("K18","high level bins","4,928",cg[k==5,count],-1,p,"bins"),
 claim("K18","high level CG","+2.34",cg[k==5,mean],2,p,pp),
 claim("K18","high level CAC","+3.27",ca[k==5,mean],2,p,pp),
 claim("K19","low level bins","1,748",cg[k==1,count],-1,p,"bins"),
 claim("K19","low level CG","+0.07",cg[k==1,mean],2,p,pp),
 claim("K19","low level CAC","−0.02",ca[k==1,mean],2,p,pp),
 claim("K27","high level CAC over 1 pp","73.3%",ca[k==5,percent_gain],1,p,"percent"),
 claim("K28","low level CAC over 1 pp","7.6%",ca[k==1,percent_gain],1,p,"percent"),
 claim("K42","pooled level interaction","+2.56",fit[spec=="pooled",difference],2,m,pp),
 claim("K43","control level interaction","+2.59",fit[spec=="control",difference],2,m,pp),
 claim("K44","change interaction","−0.04",fit[spec=="shift",difference],2,m,pp),
 claim("K44","change interaction lower","−0.21",fit[spec=="shift",chrom_low],2,m,pp),
 claim("K44","change interaction upper","+0.16",fit[spec=="shift",chrom_high],2,m,pp))
save_checks("97c18",do.call(rbind,cells))

