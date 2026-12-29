# Rscript verification/contacts/check_37x.R
# Require matching library IDs, assignments, contrasts at the original
# heights and all adult estimates. Compare direct allocations and Welch
# calculations after recalibration to 1e-11 absolute and 1e-10 relative.
source("verification/contacts/compare.R")
folder <- "37_nuclear/identity"
out <- file.path(folder,"rescaled")
fixed <- fread(file.path(folder,"effects.tsv.gz"))
scaled <- fread(file.path(out,"effects.tsv.gz"))
values <- readRDS(file.path(out,"libraries.rds"))
assignments <- readRDS(file.path(folder,"assignments.rds"))
key <- c("study","version","mark","age","design")
checks <- list()
checks$recorded <- check_columns(scaled[version == "recorded"],fixed[version == "recorded"],
              "same labels and heights",key,tolerance = 1e-11,relative = 1e-10,
              exact = c("n_ctrl","n_mut","n_perm","p_perm"))
checks$adult <- check_columns(scaled[age == "adult"],fixed[age == "adult"],"adult fixed",key)
locus <- fread(file.path(out,"loci.tsv.gz"))[version == "recorded"]
baseline <- fread(file.path(folder,"locus.tsv.gz"))[version == "recorded"]
locus[,measurement := paste0("early_",mark)]
checks$locus <- check_columns(locus,baseline,"fixed locus values",c("measurement","source_index","panel"),tolerance = 1e-12)
for (v in names(assignments)) for (source_id in unique(scaled$study)) {
    panel <- values[[paste(v,source_id)]]
    fields <- setdiff(names(panel),c("track","value"))
    ids <- unique(panel[,..fields])
    ids[,design := .I]
    x <- dcast(ids[panel,on = fields],design ~ track,value.var = "value")
    for (label in c("zac","zub")) {
        libraries <- subset(assignments[[v]],mark == label & stage == "early")
        y <- as.matrix(x[,libraries$track,with = FALSE])
        mut <- libraries$condition == "mut"
        t_values <- t(apply(y,1,function(a) {
            z <- t.test(a[mut],a[!mut])
            c(lo = z$conf.int[1],hi = z$conf.int[2],p = z$p.value)
        }))
        delta <- rowMeans(y[,mut]) - rowMeans(y[,!mut])
        allocations <- combn(ncol(y),sum(mut),function(i) rowMeans(y[,i]) - rowMeans(y[,-i]))
        fraction <- rowMeans(abs(allocations) >= abs(delta)-1e-10)
        independent <- cbind(data.table(design = x$design,delta,n_perm = ncol(allocations),p_perm = fraction),
                             as.data.table(t_values))
        selected <- scaled[study == source_id & version == v & mark == label]
        name <- paste(v,source_id,label)
        checks[[name]] <- check_columns(selected[age == "early"],independent,name,"design",
                         tolerance = 1e-11,relative = 1e-10,exact = c("n_perm","p_perm"))
        late <- selected[age == "adult"][order(design)]
        early <- selected[age == "early"][order(design)]
        a <- late$se^2
        b <- early$se^2
        se <- sqrt(a+b)
        df <- (a+b)^2/(a^2/late$df + b^2/early$df)
        shift <- late$delta - early$delta
        change <- data.table(design = late$design,delta = shift,df,se,
                        lo = shift-qt(.975,df)*se,hi = shift+qt(.975,df)*se)
        checks[[paste(name,"age")]] <- check_columns(selected[age == "adult_minus_early"],change,
              paste(name,"age"),"design",tolerance = 1e-11,relative = 1e-10)
    }
}
write_comparisons(checks,"37x.tsv")
