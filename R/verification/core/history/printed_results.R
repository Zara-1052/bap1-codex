# Rscript verification/core/history/printed_results.R
# From research/R check the numbers in the three short synthesis logs.
# These printouts are verification targets only. Study estimates come
# from 38s, 86h, 87u and 88m. Exact membership and count checks throughout.
# Allow 5.1e-9 or 5.1e-7 for eight- or six-decimal displays. For full
# precision use 1e-10 for group means and 1e-7 in the 88m18 comparison.
source("shared/precision.R")
out <- "verification/core/history"
read_log <- function(name) readLines(paste0("../logs/synthesis_",name,"_primary.log"))
numbers <- function(s) {
    # The 64 in the printed Python type is not part of the measurement.
    clean <- gsub("np.float64","",s,fixed=TRUE)
    as.numeric(unlist(regmatches(clean,gregexpr("-?[0-9]+[.][0-9]+|-?[0-9]+",clean))))
}
check <- function(source,line,name,actual,printed,limit=0) {
    stopifnot(length(actual)>0,length(actual)==length(printed),!anyNA(c(actual,printed)))
    data.frame(source,line,label=name,order=seq_along(actual),actual=as.numeric(actual),
               printed,limit,absolute_difference=abs(as.numeric(actual)-printed),
               passed=abs(as.numeric(actual)-printed)<=limit)
}
# 1. Suffix assignment changes early variation but not the mean.
r <- read_log("reading")
folder <- "38_gene_contacts/tables/synthesis"
arms <- read.delim(file.path(folder,"arm_age_intervals.tsv"))
tests <- list()
for (i in 1:4) {
    x <- numbers(r[i])
    at <- 1+x[1]+2*x[2]
    stopifnot(arms$method[at]==c("original","reverse_female","reverse_male","reverse_both")[at])
    tests[[paste0("interval",i)]] <- check("reading",i,arms$method[at],
        unlist(arms[at,c("estimate","lo","hi")]),x[3:5],1e-10)
}
regions <- read.delim(file.path(folder,"accessible_regions.tsv.gz"))
for (i in 5:8) {
    group <- c("all","ATAC","outside_ATAC","same_genes")[i-4]
    selected <- regions[regions$selection==group,c("inside","rest")]
    stopifnot(nrow(selected)>0)
    tests[[group]] <- check("reading",i,group,colMeans(selected),numbers(r[i]),5.1e-9)
}
joint <- read.delim(file.path(folder,"share_signs.tsv.gz"))
counts <- with(joint,c(nrow(joint),sum(both_shares_lower),sum(opposed),sum(opposed & both_shares_lower)))
tests$overlap <- check("reading",9,"typed overlap",counts,numbers(r[9]))
rna <- read.delim("86_chemical_balance/tables/RNA_thresholds.tsv")
for (i in 10:15) {
    keys <- strsplit(r[i],"'")[[1]][c(2,4)]
    a <- rna[rna$scope==keys[1] & rna$criterion==keys[2],]
    stopifnot(nrow(a)==1L,a$subsets==21)
    tests[[paste0("rna",i)]] <- check("reading",i,paste(keys,collapse=" "),
        unlist(a[c("early","low","middle","high","higher")]),numbers(sub("^.*[)] ","",r[i])))
}

# 2. General age features, adult changes at high and low positions,
# limits after replacing the controls and the full label enumeration.
a <- read_log("activity")
folder <- "87_activity_limits/tables"
reference <- read.delim(file.path(folder,"exchange_reference.tsv"))
for(i in 2:6) {
    id <- strsplit(a[i]," ")[[1]][2]
    value <- reference[reference$feature==id,c("high","low")]
    tests[[paste0("input",i)]] <- check("activity",i,id,unlist(value),
        numbers(sub("^[^[]*","",a[i])),5.1e-9)
}
adult <- read.delim(file.path(folder,"adult_contrasts.tsv"))
for(i in c(7,11)) {
    mark <- strsplit(a[i]," ")[[1]][2]
    value <- adult[adult$mark==mark,c("high_log","low_log","ratio")]
    tests[[paste0("adult",i)]] <- check("activity",i,mark,unlist(value),numbers(a[i]),1e-10)
}
bounds <- read.delim(file.path(folder,"adult_check.tsv"))
tests$limits <- check("activity",8,"control and mutant limits",
    unlist(bounds[c("max_control","min_mutant")]),numbers(a[8]),1e-10)
tests$residual <- check("activity",9,"residual",bounds$delta,numbers(a[9])[1],1e-10)
tests$interval <- check("activity",9,"residual interval",c(bounds$lo,bounds$hi),numbers(a[9])[-1],5.1e-9)
permutations <- read.delim(file.path(folder,"assignments.tsv"))
tests$labels <- check("activity",10,"labels",c(sum(permutations$as_extreme),nrow(permutations)),numbers(a[10]))
fifths <- read.delim("87_activity_limits/figures/fifths.tsv")
for(i in 18:22) {
    obs <- numbers(a[i])
    value <- fifths$effect[fifths$rank==obs[1]]
    tests[[paste0("rank",i)]] <- check("activity",i,paste("rank",obs[1]),
      c(min(value),mean(value),max(value)),obs[-1],5.1e-7)
}

# 3. Keep the five original conditional summaries apart from the
# subsequent R check of all columns. The archived maximum deviation
# refers to a text exchange. The R inputs preserve more digits.
b <- read_log("maturation")
folder <- "88_maturation/tables"
limits <- read.delim(file.path(folder,"extended_bounds.tsv"))
value <- limits$mean[match(c("adult_effect","maximum_exchange"),limits$profile)]
tests$maturation <- check("maturation",2,"shared sites",value,numbers(b[2]),1e-7)
for (i in 3:4) {
    code <- if (i==3) "cg" else "cac"
    terms <- read.delim(file.path(folder,paste0(code,"_bounds.tsv")))
    tests[[code]] <- check("maturation",i,code,nrow(terms),numbers(b[i]))
}
condition <- read.delim(file.path(folder,"conditional.tsv"))
five <- c("core_effect","mid_effect","outer_effect","outer_development","core_development")
tests$count <- check("maturation",6,"five columns",sum(condition$column %in% five),numbers(b[6]))
levels <- read.delim(file.path(folder,"extended_levels.tsv"))
profiles <- c("P7","P21","Granule","weeks7a","weeks7b","weeks79a","weeks79b","P12_C","P12_M","adult_C","adult_M")
tests$levels <- check("maturation",7,"levels",length(as.matrix(levels[profiles])),numbers(b[7])[1])

# The initial chemical-balance table labelled the measured n as the
# starting number. Check both restored and retained counts from the log.
z <- readLines("../investigations/discordance/logs/denominator_verify.log")
den <- read.delim("86_chemical_balance/tables/denominators.tsv")
for(i in 5:6) {
    info <- strsplit(trimws(z[i])," +")[[1]]
    actual <- den[den$unit==info[2] & den$group==info[3],]
    tests[[paste0("den",i)]] <- check("denominator_verify",i,info[2],
        c(actual$before,actual$n),as.numeric(info[4:5]))
}
result <- do.call(rbind,tests)
write_precise(result,file.path(out,"printed_results.tsv"))
print(table(result$source,result$passed))
print(aggregate(absolute_difference~limit,result,max))
if (!all(result$passed)) {print(subset(result,!passed));stop("Review original display")}
