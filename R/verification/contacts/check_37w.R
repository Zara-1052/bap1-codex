# Rscript verification/contacts/check_37w.R
# Compare the reassembled recorded contrasts with all 37l–o outputs.
# The transfer uses full-precision decimal values. Require 1e-11 absolute
# and 1e-10 relative after independent reductions and allocation fractions.
source("verification/contacts/compare.R")
out <- "37_nuclear/identity"
old <- "37_nuclear/tables"
marks <- c("zac","zub")
effects <- fread(file.path(out,"effects.tsv.gz"))
samples <- readRDS(file.path(out,"assignments.rds"))
read <- function(file) fread(file.path(old,paste0(file,".tsv.gz")))[mark %in% marks]
timing <- rbind(read("lineage_timing"),read("frank_timing"))
setnames(timing,"stage","age")
history <- list(phenotype = read("phenotype_effects"),timing = timing,
                strength = read("strength_effects"),midpoint = read("midpoint_effects"))
files <- c(phenotype = "phenotype.tsv",timing = "timing.tsv.gz",
           strength = "strength.tsv.gz",midpoint = "midpoint.tsv.gz")
summary <- fread(file.path(out,"summary.tsv"))
prior <- fread(file.path(old,"locus_summary.tsv"))
checks <- list(check_columns(summary[version == "recorded"],prior[measurement %in% c("early_zac","early_zub")],
         "locus summaries",c("group","measurement"),tolerance = 1e-12,exact = c("n","positive","negative")))
profile <- fread(file.path(out,"locus.tsv.gz"))
x <- fread(file.path(old,"locus_effects.tsv.gz"))
for (label in c("early_zac","early_zub")) {
    checks[[label]] <- check_columns(profile[measurement == label & version == "recorded"],
             x[,.(chrom,start,end,panel,source_index,delta = get(label))],label,tolerance = 1e-12,
             exact = c("start","end","source_index"))
}
endpoints <- c("delta","se","df","lo","hi","p","n_ctrl","n_mut","wt","mut","min_pair","max_pair","n_perm","p_perm")
for (name in names(files)) {
    raw <- fread(file.path(out,files[name]))
    fields <- setdiff(names(raw),c("track","value"))
    keys <- c(fields,"age","mark")
    fitted <- effects[study == name]
    checks[[name]] <- check_columns(fitted[version == "recorded"],history[[name]],name,
               keys,fields = endpoints,tolerance = 1e-11,relative = 1e-10,exact = c("n_ctrl","n_mut","n_perm","p_perm"))
    ids <- unique(raw[,..fields])
    ids[, design := .I]
    wide <- dcast(ids[raw,on = fields],design ~ track,value.var = "value")
    for (version_id in names(samples)) for (label in marks) {
        meta <- as.data.table(samples[[version_id]])[mark == label & stage == "early"]
        x <- as.matrix(wide[,meta$track,with = FALSE])
        mutant <- meta$condition == "mut"
        # Refit each early phenotype with base t.test, and directly
        # enumerate each label subset with independent group averages.
        fit <- t(apply(x,1L,function(y) {
            test <- t.test(y[mutant],y[!mutant])
            c(lo = test$conf.int[1],hi = test$conf.int[2],p = test$p.value)
        }))
        delta <- rowMeans(x[,mutant]) - rowMeans(x[,!mutant])
        permutations <- combn(ncol(x),sum(mutant),function(i)
                       rowMeans(x[,i,drop = FALSE]) - rowMeans(x[,-i,drop = FALSE]))
        fraction <- rowMeans(abs(permutations) >= abs(delta) - 1e-10)
        trial <- cbind(data.table(design = wide$design,delta,n_ctrl = sum(!mutant),n_mut = sum(mutant),
                             n_perm = ncol(permutations),p_perm = fraction),as.data.table(fit))
        test <- fitted[version == version_id & age == "early" & mark == label]
        key <- paste(name,version_id,label)
        checks[[key]] <- check_columns(test,trial,key,"design",tolerance = 1e-11,relative = 1e-10,
                               exact = c("n_ctrl","n_mut","n_perm","p_perm"))
        age <- fitted[version == version_id & mark == label,c("age","design","delta","se","df"),with = FALSE]
        a <- age[age == "adult"][order(design)]
        b <- age[age == "early"][order(design)]
        v <- a$se^2 + b$se^2
        df <- v^2 / (a$se^4 / a$df + b$se^4 / b$df)
        expected <- data.table(design = a$design,delta = a$delta - b$delta,se = sqrt(v),df)
        checks[[paste(key,"age")]] <- check_columns(age[age == "adult_minus_early"],expected,
                        paste(key,"age"),"design",tolerance = 1e-11,relative = 1e-10)
    }
}
write_comparisons(checks,"37w.tsv")
