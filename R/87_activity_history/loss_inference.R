# 87_activity_history/loss_inference.R
# Fractional loss kappa = 1 − mutant/control, where both numbers
# are mean log ratios. Keep the two variance contributions separate
# to estimate df for the P12 minus adult contrast.
age_loss <- function(y,samples,age) {
  ctrl <- y[samples$stage==age & samples$gt=="ctrl"]
  mut <- y[samples$stage==age & samples$gt=="mut"]
  a <- mean(ctrl)
  b <- mean(mut)
  variance <- c(var(mut)/length(mut)/a^2,b^2*var(ctrl)/length(ctrl)/a^4)
  list(ctrl=a,effect=b-a,kappa=1-b/a,se=sqrt(sum(variance)),
       variance=variance,df=c(length(mut)-1,length(ctrl)-1))
}
loss_difference <- function(y,samples) {
  e <- age_loss(y,samples,"P12")
  a <- age_loss(y,samples,"adult")
  components <- c(e$variance,a$variance)
  v <- sum(components)
  df <- v^2/sum(components^2/c(e$df,a$df))
  d <- e$kappa-a$kappa
  half <- qt(.975,df)*sqrt(v)
  data.frame(ctrl_P12=e$ctrl,ctrl_adult=a$ctrl,eff_P12=e$effect,eff_adult=a$effect,
       kappa_P12=e$kappa,se_P12=e$se,kappa_adult=a$kappa,se_adult=a$se,
       kappa_diff=d,diff_se=sqrt(v),z_lo=d-1.96*sqrt(v),z_hi=d+1.96*sqrt(v),satt_df=df,
       t_lo=d-half,t_hi=d+half,interaction=a$effect-e$effect,
       pred_common_mean_kappa=-(e$kappa+a$kappa)/2*(abs(e$ctrl)+abs(a$ctrl)),
       algebraic_gap=d*(abs(a$ctrl)-abs(e$ctrl))/2)
}
