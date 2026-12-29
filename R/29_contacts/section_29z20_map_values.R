# 29_contacts/section_29z20_map_values.R
# Which displayed positions compare the same contacts, signals and common CpGs?
# Unit    a smoothed 5 kb contact position, a 1 kb signal tile or a library and P7 partner
# Inputs  29p02 loci, 29z03 regions, 29z05–07 contacts and 29z12 chromatin profiles
# Outputs 29_contacts/tables/ zic_profile_display.tsv, zic_signal_display.tsv.gz and zic_map.rds
# Working directory research/R
# Rscript 29_contacts/section_29z20_map_values.R

library(data.table)
setDTthreads(1L)
source("29_contacts/zic_regions.R")
source("shared/decimal_input.R")
focus <- c("P7_90698","P7_91130","P7_91957")
x_limits <- c(90.605,92.065)
profile <- fread(file.path(zic_root,"zic_contact_profiles.tsv.gz"),na.strings="NA")
signals <- readRDS(file.path(zic_root,"zic_profiles.rds"))[region=="tile"]
tracks <- c("ub_d","ac_d","me3_d","ring_d","sum_d")
labels <- c("H2AK119ub","H3K27ac","H3K27me3","RING1B","Modified CG\nΔ pp")

# 29z20.1  Sum neighboring contacts only where all three positions are observed ----
# Take the three-position mean of O/E separately for each library.
# Transform the means first and only then average three log values
# within each genotype. Original edge gaps must remain gaps.
adult <- profile[anchor=="Zic_TSS" & age=="adult"][order(sample,start)]
stopifnot(!anyDuplicated(adult,by=c("sample","start")))
adult[,average:=frollmean(oe,3L,align="center",na.rm=FALSE),by=sample]
adult[,c("mb","level","genotype"):=list((start+2500)/1e6,log2(1+average),sub("_M[1-3]$","",sample))]
wide <- dcast(adult,start~sample,value.var="average")
mean_tracks <- adult[,.(n=.N,level=mean(level,na.rm=TRUE)),by=.(mb,genotype)]
stopifnot(all(mean_tracks$n==3L))
mean_tracks[!is.finite(level),level:=NA_real_]
print(adult[between(start,90690000,90700000) & sample=="ctrl_M1"])
write_precise(wide,file.path(zic_root,"zic_profile_display.tsv"))

# 29z20.2  Weight each clean DNA tile by its number of shared CpGs ----
# The original display read short decimal forms of the stored
# single-precision tile values. It required at least eight retained
# CpGs across five consecutive tiles, skipping masked CpGs.
np <- reticulate::import("numpy",convert=FALSE)
digits <- lapply(signals[,..tracks],function(x) {
  text <- array_from_file(np$asarray(x,dtype="float32")$astype("U"))
  text[is.na(x)] <- NA_character_
  text
})
printed <- as.data.table(reparse_decimal(as.data.frame(digits,check.names=FALSE)))
coverage <- ifelse(signals$clean,signals$ncg,0L)
n <- frollsum(coverage,5L,align="center")
numerator <- frollsum(ifelse(is.na(printed$sum_d),0,printed$sum_d)*coverage,5L,align="center")
change <- ifelse(n>=8,numerator/n*100,NA_real_)
cg_support <- signals[,.(start,end,center,clean,ncg)]
cg_support[,c("usable_cpg","window_cpg","weighted_sum","change_pp"):=list(coverage,n,numerator,change)]
write_precise(cg_support,file.path(zic_root,"zic_display_cpg.tsv.gz"))
panel <- rbindlist(lapply(tracks,function(name) {
  value <- if (name=="sum_d") change else ifelse(signals$clean,printed[[name]],NA_real_)
  data.table(center=signals$center,mark=name,display_value=value)
}))
write_precise(panel,file.path(zic_root,"zic_signal_display.tsv.gz"))
panel[,mb:=center/1e6]
scale_ticks <- list(c(-2,0,2),c(-2,0,2),c(0,2,4),c(0,2,4),c(-20,0,40))
scale_ranges <- lapply(seq_along(tracks),function(i) {
  heights <- panel[mark==tracks[i] & between(mb,x_limits[1],x_limits[2]),display_value]
  bounds <- range(c(heights,scale_ticks[[i]]),na.rm=TRUE)
  bounds+c(-.045,.045)*diff(bounds)
})

# 29z20.3  Annotate contacts, strand-dependent direction and paired estimates ----
# Plot each P7 fragment once. The bottom-left values are paired
# log ratios within libraries. The right intervals are the adult
# mutant-minus-control differences for each contact considered alone.
p7 <- unique(fread(file.path(zic_root,"zic_riegman.tsv")),by="PIF_ID")
p7 <- p7[pif_start/1e6<=x_limits[2] & pif_end/1e6>=x_limits[1],.(PIF_ID,pif_start,pif_end,active)]
bands <- p7_regions[match(focus,region),.(region,left=start/1e6,right=end/1e6)]
bands[,mid:=as.numeric(sub("P7_","",region))/1000]
bands[,label:=sprintf("%.2f Mb",mid)]
gold <- data.table(left=91.4037,right=91.412)
genes <- models[match(c("Gm28703","Zic1","Zic4","Gm29478","Gm31409"),name)]
genes[,from:=ifelse(strand=="+",start,end)/1e6]
genes[,to:=ifelse(strand=="+",end,start)/1e6]
choices <- fread(file.path(zic_root,"zic_contact_choices.tsv"))
choices[,genotype:=sub("_M[1-3]$","",sample)]
choices[,x:=(age=="adult")*2.5+(genotype=="mut")]
choices[,draw_x:=x+(seq_len(.N)-2L)*.09,by=x]
means <- choices[,.(n=.N,preference=mean(preference)),by=.(age,genotype,x)]
stopifnot(all(means$n==3L))
sides <- fread(file.path(zic_root,"zic_contact_sides.tsv"))
primary <- sides[scheme=="ice" & flank==1L & view=="both" & measure=="log_oe" &
                 a==focus[1] & b==focus[3]]
effect <- fread(file.path(zic_root,"zic_contact_effects.tsv"))
points <- effect[age=="adult" & scheme=="ice" & flank==1L & anchor=="Zic_TSS" &
                 estimand=="log_oe" & startsWith(partner,"P7_")][order(partner)]
points[,c("mb","selected"):=list(as.numeric(sub("P7_","",partner))/1000,partner %in% focus)]
stopifnot(nrow(points)==8L,nrow(primary)==1L)
print(points[,.(partner,mb,selected,effect,low,high)])
map <- list(x=x_limits,contacts=adult,mean_tracks=mean_tracks,panel=panel,tracks=tracks,
            labels=labels,ticks=scale_ticks,ranges=scale_ranges,p7=p7,bands=bands,gold=gold,
            genes=genes,choices=choices,means=means,primary=primary,points=points)
saveRDS(map,file.path(zic_root,"zic_map.rds"))
cat("Saved plotted profiles, CpG denominators and point estimates in",zic_root,"\n")
