# Rscript verification/external/check_97mt05.R
# Earlier tables printed 11 significant digits. For levels and bootstrap
# limits up to 20 points allow 2e-9 point for printing and arithmetic
# on saved chromosome sums. Verify all rounding and membership separately.
source("verification/external/meeting_words.R")
profiles <- table97("normal_profiles")
exchange <- table97("exchange")
age <- table97("age_alignment")
reference <- function(x) read.delim(paste0("../reviews/synthesis_maturation/results/",x,".tsv"))
bounds <- reference("extended_bounds")
changes <- reference("extended_changes")
samples <- reference("figure_samples")
fig <- reference("figure_values")
cols <- c("estimate","lo","hi")
targets <- c("mean","lo","hi")
d <- exchange
names(d)[match(cols,names(d))] <- targets
x <- rbind(subset(changes,term=="early" & metric=="D")[targets],
    bounds[match(c("adult_effect","maximum_exchange","excess"),bounds$profile),targets])
delta <- data.frame(term=d$term,d[targets]-x)
write_precise(delta,"verification/external/97mt05_intervals.tsv")
external <- subset(profiles,external)
expected <- samples$core[match(external$profile,samples$pool)]
actual <- aggregate(core~plotted,profiles,mean)
published <- subset(fig,metric=="core")
stopifnot(setequal(actual$plotted,published$profile),!anyNA(expected),
    all(profiles$profile %in% bounds$profile))
diffs <- c(unlist(delta[-1]),external$core-expected,
    profiles$adjusted-bounds$mean[match(profiles$profile,bounds$profile)],
    actual$core-published$mean[match(actual$plotted,published$profile)])
cat("Largest discrepancy in",length(diffs),"changes, limits or gaps:",max(abs(diffs)),"\n")
stopifnot(max(abs(diffs))<2e-9)
mutant <- profiles$core[profiles$profile=="adult_M"]
control <- profiles$core[profiles$profile=="adult_C"]
early <- subset(exchange,term=="early")
adult <- subset(exchange,term=="adult")
permitted <- exchange$estimate[exchange$term=="permitted"]
n <- nrow(external)
k <- sum(profiles$allowed)
max_gap <- max(abs(external$core))
cat("Maximum absolute gap before rounding:",sprintf("%.12f",max_gap),"points\n")
a <- function(...) release(14,...)
b <- function(...) html(22,...)
l <- function(...) claim("layout",14,...)
r <- function(...) claim("review",14,...)
rows <- rbind(
    l("Key result","adult mutant gap","15.54",mutant),
    l("Explanation","adult control gap","0.52",control),
    l("Qualification","external lower","−0.64",min(external$core)),
    l("Qualification","external upper","+0.16",max(external$core)),
    r("Key result","adult mutant gap","15.54",mutant),
    r("Explanation","adult control gap","0.52",control),
    r("Explanation","maximum external magnitude","0.64",max_gap),
    r("Qualification","adult adjusted effect","13.36",adult$estimate),
    r("Qualification","exchange bound","2.35",permitted),
    a("Key result","adult mutant gap","15.54",mutant),
    a("Explanation","adult control gap","0.52",control),
    a("Explanation","maximum external magnitude","0.64",max_gap),
    a("Qualification","adult adjusted effect","13.36",adult$estimate),
    a("Qualification","exchange bound","2.35",permitted),
    a("note 2","pooled external profiles","Five displayed",length(unique(external$plotted)),5),
    a("note 2","external profiles","seven profiles",n,7),
    a("note 2","studies","three studies",length(setdiff(unique(fig$source),"Lab")),3),
    a("note 3","adult mutant gap","15.54",mutant),
    a("note 4","adult adjusted effect","+13.36",adult$estimate),
    a("note 4","lower bound","12.22",adult$lo),a("note 4","upper bound","14.52",adult$hi),
    a("note 4","early adjusted effect","+2.01",early$estimate),
    a("note 4","exchange bound","2.35",permitted),
    a("note 4","external profiles","seven reference",n,7),
    a("note 4","control profiles","two control",k-n,2),
    b("td 1","external profiles","Seven normal",n,7),
    b("td 2","external lower","−0.64",min(external$core)),
    b("td 2","external upper","+0.16",max(external$core)),
    b("td 4","control","+0.52",control),b("td 6","mutant","+15.54",mutant),
    b("p 1","early adjusted effect","+2.01",early$estimate),
    b("p 1","adult adjusted effect","+13.36",adult$estimate),
    b("p 1","exchange bound","2.35",permitted),
    b("p 1","normal profiles","nine normal",k,9))
save_claims(rows,"05")
# Explain "nearly half" by reporting the continuous value. There was
# no specified test threshold for that verbal summary.
print(subset(age,metric=="share"))
stopifnot(subset(age,metric=="share")$slope<0)
