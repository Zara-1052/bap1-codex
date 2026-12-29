# 23_peak_coordinates/section_23co08_reference_scales.R
# Can one additional base alter the normalization of an entire adult library?
# Unit    one library scale and one log2 mutant/control effect by collection, class and rule
# Inputs  24nj–k and 24nv class effects, original and corrected releases, including shallow draws
# Outputs library factors, class differences and threshold crossings by release
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co08_reference_scales.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("23_peak_coordinates/paired_measurements.R")
study <- "24_normalization"
original <- file.path(study,"tables")
revised <- file.path(out,study)
# 23co08.1  Show how a count at one peak can affect a distant class ----
# An altered peak count enters the normalization factor if that mark's
# peak set supplies the reference. A class-level change is the sum of
# its observed log share change and the collection's estimated offset.
read_classes <- function(folder,part="class_effects_by_unit.tsv") {
  fread(file.path(folder,part),colClasses=list(character="unit"))
}
rule <- "M3_tmm_peaks"
initial <- read_classes(file.path(original,"exact"))[mark=="H2AK119ub" & system=="adult" &
                                            cls=="active" & method==rule]
updated <- read_classes(file.path(revised,"exact"))[mark=="H2AK119ub" & system=="adult" &
                                            cls=="active" & method==rule]
example <- measurement_changes(initial,updated,c("method","unit","cls"),c("share_effect","S","effect"))
print(example)

# 23co08.2  Hold the earlier corrections and depth choices fixed ----
# The main, registered, rounding and combined estimates predate the
# exact integer cutoff. The exact analysis uses the corrected plotted
# library assignment. The K36 negative control is an ESC analysis only.
suffixes <- c(main="",registered="_registered",rounding="_rounding",combined="_combined",
              s1="_ds1p45M_s1",s2="_ds1p45M_s2",s3="_ds1p45M_s3",k36="_k36")
factors <- effects <- list()
for (support in c("initial","exact")) {
  folder <- if (support=="exact") "exact" else "."
  releases <- if (support=="exact") c("main","s1","s2","s3","k36") else names(suffixes)
  for (version in releases) {
    id <- paste(support,version,sep="_")
    ext <- paste0(suffixes[[version]],".tsv")
    f <- file.path(folder,paste0("library_scales",ext))
    a <- read_classes(original,f)
    b <- read_classes(revised,f)
    terms <- grep("^M",names(a),value=TRUE)
    # Some scales apply only to one system. Keep the same method list
    # for all samples and make missing methods explicit.
    keys <- c("name","system","mark","unit","genotype")
    l <- melt(a,id.vars=keys,measure.vars=terms,variable.name="method",value.name="scale",variable.factor=FALSE)
    r <- melt(b,id.vars=keys,measure.vars=terms,variable.name="method",value.name="scale",variable.factor=FALSE)
    factors[[id]] <- measurement_changes(l,r,c(keys,"method"),"scale")
    f <- file.path(folder,paste0("class_effects_by_unit",ext))
    x <- read_classes(original,f)
    y <- read_classes(revised,f)
    z <- paired_rows(x,y,c("system","mark","unit","method","cls"))
    delta <- z$as_read[,.(system,mark,unit,method,cls,as_read=effect,old_offset=S,old_share=share_effect)]
    delta[,workbook:=z$workbook$effect]
    delta[,offset_change:=z$workbook$S-old_offset]
    delta[,share_change:=z$workbook$share_effect-old_share]
    delta[,change:=workbook-as_read]
    delta[,changed_sign:=sign(workbook)!=sign(as_read)]
    effects[[id]] <- delta
  }
}
scales <- rbindlist(factors,idcol="version")
estimates <- rbindlist(effects,idcol="version")
print(scales[version=="exact_main" & change!=0,
             .(changed=.N,max_abs=max(abs(change))),by=.(mark,method)])
print(estimates[changed_sign==TRUE])
write_precise(scales,file.path(summary_dir,"normalization_library_factors.tsv.gz"))
write_precise(estimates,file.path(summary_dir,"normalization_class_effects.tsv.gz"))

# 23co08.3  Count agreement across the tested normalizations ----
# Give equal weight to each collection date. The range of signs is a
# sensitivity to the reference assumption, separate from uncertainty
# across collections under any one rule.
averages <- estimates[,.(n=.N,as_read=mean(as_read),workbook=mean(workbook),
      changes_by_date=sum(changed_sign),max_date_change=max(abs(change))),by=.(version,system,mark,method,cls)]
averages[,change:=workbook-as_read]
averages[,changed_sign:=sign(workbook)!=sign(as_read)]
print(averages[version=="exact_main" & system=="adult" & mark=="H2AK119ub",
        .(methods=.N,negative_before=sum(as_read<0),negative_after=sum(workbook<0),
          lower=min(workbook),upper=max(workbook)),by=cls])
print(averages[changed_sign==TRUE])
write_precise(averages,file.path(summary_dir,"normalization_class_means.tsv.gz"))
cat("Saved scale, class and date contrasts in",summary_dir,"\n")
