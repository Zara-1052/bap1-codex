# 92_provenance/section_92p3_reference_doses.R
# How sensitive are the July control counts to different reference mixtures?
# Unit  retained midpoint for adult H2AK119ub, overlapping read for H2A.Z
# Inputs  92p1 fragment counts, 92p2 laboratory read counts
# Outputs  92_provenance/tables/markers/{dose_members,dose_tests}.tsv
# Working directory  research/R. Rscript 92_provenance/section_92p3_reference_doses.R
# Exploratory. Read and fragment tails do not identify an animal's genotype.

source("92_provenance/region_markers.R")
out <- "92_provenance/tables/markers"
ub <- fread(file.path(out,"midpoints.tsv"))[filter=="q30u" & startsWith(public_name,"H2AK119ubLate")]
z <- fread(file.path(out,"bam_counts.tsv"))[assay=="H2AZ"]

# 92p3.1  Set the reference libraries before examining a probability -------
# The archived screen leaves out Ctrl3 when measuring its own reference.
# It omits the control numbered 5 from the H2A.Z controls because that
# BAM has no deletion-interval reads. Show its inclusion separately.
ub[,role:=fcase(public_name=="H2AK119ubLateCtrl3","target",grepl("Ctrl",public_name),"ctrl",default="mut")]
z[,role:=fcase(genotype=="ctrl" & replicate==1,"target",genotype=="ctrl" & replicate==5,"excluded",
             genotype=="ctrl","ctrl",default="mut")]
x <- rbind(ub[,.(assay="H2AK119ub",sample=public_name,unit="fragment",role,d=n_deleted,f=n_flanks)],
           z[,.(assay="H2AZ",sample=bam,unit="read",role,d=bap1_del,f=bap1_flank)])
print(x[role %in% c("target","excluded")])
write_precise(x,file.path(out,"dose_members.tsv"))

# 92p3.2  Compare observed counts with three descriptive reference models --
# The middle model averages density ratios before converting back to an
# expected deleted-interval fraction. It assumes equal contributions from
# the two reference states. The two tails are reported separately.
test_dose <- function(data) {
    density <- data[,.(ratio=deletion_ratio(sum(d),sum(f))),by=role]
    rc <- density[role=="ctrl",ratio]
    rm <- density[role=="mut",ratio]
    r <- data.table(model=c("ctrl","mut","middle"),ratio=c(rc,rm,(rc+rm)/2))
    length_d <- sites[region=="deleted",bp]
    length_f <- sites[region %in% c("left","right"),sum(bp)]
    n <- data[role=="target",d+f]
    hit <- data[role=="target",d]
    stopifnot(length(n)==1L)
    r[,`:=`(p=ratio*length_d/(ratio*length_d+length_f),hits=hit,total=n,
            observed_ratio=density[role=="target",ratio])]
    r[,`:=`(lower=pbinom(hits,total,p),upper=pbinom(hits-1L,total,p,lower.tail=FALSE))]
    r
}
first <- x[role!="excluded",test_dose(.SD),by=assay]
extended <- copy(x[assay=="H2AZ"])
extended[role=="excluded",role:="ctrl"]
alternative <- extended[,test_dose(.SD),by=assay]
doses <- rbindlist(list(as_recorded=first,include_fifth=alternative),idcol="reference")
print(doses)
write_precise(doses,file.path(out,"dose_tests.tsv"))
cat("Saved the inclusion decision and both one-sided tails under",out,"\n")
