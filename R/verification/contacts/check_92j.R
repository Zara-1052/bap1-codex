# Rscript verification/contacts/check_92j.R
source("verification/contacts/compare.R")
d <- "92_provenance/tables/pc1"
u <- "../reviews/opus_audit/upstream"
a <- function(f) fread(file.path(d,paste0(f,".tsv")))
b <- function(f) fread(file.path(u,"results",paste0("pc1_",f,".tsv")))
checks <- list()
# Keep signs and sample counts exact. R and SciPy both average tied ranks.
# The 1e-12 absolute allowance applies only to the final correlations.
for (k in c("orientation","agreement","orientation_50bp")) {
    saved <- switch(k,orientation=b("orientation"),agreement=b("library_agreement"),
             orientation_50bp=fread(file.path(u,"verify/results/pc1_orientation_spot.tsv")))
    keys <- switch(k,orientation=c("chrom","age","lib"),agreement=c("chrom","age"),
             orientation_50bp=c("chrom","col"))
    fresh <- a(k)
    checks[[k]] <- check_columns(fresh,saved,k,keys=keys,exact="n_bins",tolerance=1e-12)
    fields <- grep("rho",names(saved),value=TRUE)
    for (f in fields) {
        set(saved,j=f,value=sign(saved[[f]]))
        set(fresh,j=f,value=sign(fresh[[f]]))
    }
    checks[[paste0(k,"_sign")]] <- check_columns(fresh,saved,paste(k,"signs"),keys=keys,fields=fields)
}
checks$homer <- check_columns(a("homer_summary"),data.table(age=c("adult","P13"),rows=95394,
            matched=95394,ctrl=0,mut=0,change=0,homer=3.3333394378054493e-10),"HOMER reports",keys="age",
            exact=c("rows","matched","ctrl","mut","change"),tolerance=1e-15)
write_comparisons(checks,"92j.tsv")
