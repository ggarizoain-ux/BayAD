# =============================================================================
# BayAD - statistics reported for the Congolese cases (Tables 1, 5, 6 and 7)
# and sensitivity analyses. Self-contained: it loads the Supplementary Material
# workspace from the working directory; the BayAD functions are not modified.
# (A) Nine analytical configurations: R, MAE, MRE, mean error, slope,
#     age-cohort bias, one-sided Hittner-May-Silver and Wilcoxon tests versus
#     configuration (1), and coverage of the unrestricted credible intervals;
#     combinations without the FIDBv3 neighbors use an analysis-only variant of
#     AgeEstimationEx with P0 = 1.
# (B) FIDBv3 nearest-neighbor mean age (Table 1).
# (C) Dependent overlapping correlations: one-sided Steiger (1980) and
#     Hittner-May-Silver (2003) tests with Holm adjustment; the z values equal
#     those of cocor::cocor.dep.groups.overlap.
# (D) Configuration (1) versus (5): one-sided paired Wilcoxon test,
#     Bland-Altman limits of agreement and percentile bootstrap 95% CIs
#     (B = 10,000; seed 2026).
# (E) Sensitivity analyses: P(E) = 0.95, 0.99, 0.999 (Brazilian case) and
#     truncation of P(E|not H) at one versus no truncation (Brazilian case and
#     configurations (4) and (5)).
# =============================================================================
if (!file.exists("Supplementary_material_Complete_R_script_vf4.gz"))
  stop("Set the working directory (setwd) to the folder that contains ",
       "\"Supplementary_material_Complete_R_script_vf4.gz\".")
load("Supplementary_material_Complete_R_script_vf4.gz")
# variant without FIDBv3 neighbors (P0 = 1), analysis only
src<-deparse(AgeEstimationEx); i<-grep("P0 = \\(1 - t2\\[i\\]\\)",src); stopifnot(length(i)==1)
src[i]<-sub("P0 = .*","P0 = 1",src[i]); AgeEstimationEx_noFIDB<-eval(parse(text=src)); environment(AgeEstimationEx_noFIDB)<-globalenv()
D<-DRCongo4; DA<-D$Age; n<-33
run<-function(k,fidb=TRUE){est<-cov<-NULL
 for(i in 1:n){R<-D$RDT[i]
  if(length(k)==0){a<-if(fidb) AgeEstimation0x(eo,R) else NULL
    if(!fidb){a<-AgeEstimation0x(eo,R); e<-a$Adj.Estimated.Age[1]; ci<-a$RegBay[2:3]} else {e<-a$Adj.Estimated.Age[2]; ci<-a$conditional.credibility.interval[3,c("ll(100%)","ul(100%)")]}}
  else {P<-sapply(1:3,function(h) unlist(D[i,paste0("p",k,h)])); if(is.null(dim(P))) P<-matrix(P,1)
    a<-if(fidb) AgeEstimationEx(eo,R,P) else AgeEstimationEx_noFIDB(eo,R,P)
    e<-a$Adj.Estimated.Age[2]; ci<-a$conditional.credibility.interval[3,c("ll(100%)","ul(100%)")]}
  est<-c(est,e); cov<-c(cov, DA[i]>=ci[1] & DA[i]<=ci[2])}
 list(est=est,cov=cov)}
cfgs<-list(
 "(1) RDT baseline"=list(k=c(),f=FALSE),
 "(2) RDT + FIDBv3"=list(k=c(),f=TRUE),
 "(6) RDT + TA3"=list(k=6,f=FALSE),
 "(7) RDT + FIDBv3 + TA3"=list(k=6,f=TRUE),
 "(8) RDT + 3 methods"=list(k=c(2,3,4),f=FALSE),
 "(4) RDT + FIDBv3 + 3 methods"=list(k=c(2,3,4),f=TRUE),
 "(9) RDT + 3 methods + TA3"=list(k=c(2,3,4,6),f=FALSE),
 "(5) RDT + FIDBv3 + 3 methods + TA3"=list(k=c(2,3,4,6),f=TRUE))
TA3 <- c(45.8,24.5,31.0,38.8,56.1,39.3,44.1,45.4,57.5,54.1,37.3,43.9,40.3,45.3,58.6,60.2,68.8,63.7,53.6,50.1,45.2,50.3,52.6,53.0,49.3,32.6,34.8,37.5,41.9,39.0,49.6,35.4,36.6)
res<-lapply(cfgs,function(c) run(c$k,c$f))
perf<-function(E,cv=NA){e<-E-DA; c(R=cor(E,DA),MAE=mean(abs(e)),MRE=100*mean(abs(e)/DA),ME=mean(e),slope=unname(coef(lm(E~DA))[2]),
 b25_34=mean(e[DA<35]),b35_49=mean(e[DA>=35&DA<50]),b50_59=mean(e[DA>=50]),cov95=100*mean(cv))}
tab<-rbind(t(sapply(res,function(r) perf(r$est,r$cov))),"(3) TA3 alone"=perf(TA3))
dep<-function(rjk,rjh,rkh){rb<-tanh((atanh(rjk)+atanh(rjh))/2); psi<-rkh*(1-2*rb^2)-.5*rb^2*(1-2*rb^2-rkh^2); c_<-psi/(1-rb^2)^2
 z<-(atanh(rjk)-atanh(rjh))*sqrt(n-3)/sqrt(2-2*c_); pnorm(z,lower.tail=FALSE)}
b<-res[[1]]$est; p<-sapply(res,function(r) if(identical(r$est,b)) NA else dep(cor(r$est,DA),cor(b,DA),cor(r$est,b)))
w<-sapply(res,function(r) if(identical(r$est,b)) NA else suppressWarnings(wilcox.test(abs(b-DA),abs(r$est-DA),paired=TRUE,alternative="greater")$p.value))
tab<-cbind(round(tab,2),HMS_p_vs1=c(round(p,3),NA),Wilcox_p_vs1=c(round(w,3),NA))
print(tab[c("(1) RDT baseline","(2) RDT + FIDBv3","(3) TA3 alone","(6) RDT + TA3","(7) RDT + FIDBv3 + TA3","(8) RDT + 3 methods","(4) RDT + FIDBv3 + 3 methods","(9) RDT + 3 methods + TA3","(5) RDT + FIDBv3 + 3 methods + TA3"),])
write.csv(tab,"configs.csv")
cat("\nCoverage of unrestricted credible intervals (nominal 80/90/95/99) and mean 95% width\n")
covtab<-NULL
for(nm in names(cfgs)){c<-cfgs[[nm]]; if(length(c$k)==0 && !c$f) next
 cv<-matrix(NA,33,4); wd<-NULL
 for(i in 1:33){R<-D$RDT[i]
  a<- if(length(c$k)==0) AgeEstimation0x(eo,R) else {P<-sapply(1:3,function(h) unlist(D[i,paste0("p",c$k,h)])); if(is.null(dim(P))) P<-matrix(P,1); if(c$f) AgeEstimationEx(eo,R,P) else AgeEstimationEx_noFIDB(eo,R,P)}
  CI<-a$conditional.credibility.interval[,c("ll(100%)","ul(100%)")]
  cv[i,]<-DA[i]>=CI[,1] & DA[i]<=CI[,2]; wd<-c(wd,diff(CI[3,]))}
 covtab<-rbind(covtab,c(round(100*colMeans(cv),1),width95=round(mean(wd),1)))
 rownames(covtab)[nrow(covtab)]<-nm}
# baseline predictive interval
cv<-matrix(NA,33,4);wd<-NULL; for(i in 1:33){a<-AgeEstimation0x(eo,D$RDT[i]); y<-log(a$RegBay[1]); lo<-log(a$RegBay[2]); s<-(y-lo)/qnorm(.975)
 for(j in 1:4){g<-c(.8,.9,.95,.99)[j]; z<-qnorm((1+g)/2); cv[i,j]<-DA[i]>=exp(y-z*s)&DA[i]<=exp(y+z*s)}; wd<-c(wd,a$RegBay[3]-a$RegBay[2])}
covtab<-rbind("(1) RDT baseline"=c(round(100*colMeans(cv),1),width95=round(mean(wd),1)),covtab)
colnames(covtab)[1:4]<-c("cov80","cov90","cov95","cov99"); print(covtab)
cat("binomial P(33/33 | 0.95) =",round(0.95^33,3)," P(>=k | 0.80) for k=31..33:",round(pbinom(30:32,33,.8,lower.tail=FALSE),4),"\n")

# ---- (B) FIDBv3 nearest neighbors: mean documented age (Table 1) -------------
d <- eo$dataok
nn_mean <- sapply(D$RDT, function(R) {
  dm <- mahalanobis(t(t(d[, 7])), R, var(d[, 7]))
  mean(d$Age[sort(dm, index.return = TRUE)$ix[1:eo$nni[3]]])
})
cat("\nFIDBv3 nearest-neighbor mean age (Table 1):\n"); print(round(nn_mean, 1))

# ---- (C) Dependent overlapping correlations (shared variable: documented age) -
est <- lapply(res, `[[`, "est")
E1 <- est[["(1) RDT baseline"]]; E2 <- est[["(2) RDT + FIDBv3"]]
E4 <- est[["(4) RDT + FIDBv3 + 3 methods"]]; E5 <- est[["(5) RDT + FIDBv3 + 3 methods + TA3"]]
dep_cor_test <- function(r_jk, r_jh, r_kh, n, method = c("steiger1980", "hittner2003")) {
  method <- match.arg(method)
  rbar <- if (method == "steiger1980") (r_jk + r_jh) / 2 else tanh((atanh(r_jk) + atanh(r_jh)) / 2)
  psi <- r_kh * (1 - 2 * rbar^2) - 0.5 * rbar^2 * (1 - 2 * rbar^2 - r_kh^2)
  z <- (atanh(r_jk) - atanh(r_jh)) * sqrt(n - 3) / sqrt(2 - 2 * psi / (1 - rbar^2)^2)
  c(z = z, p = pnorm(z, lower.tail = FALSE))
}
pairs <- list("(5) vs (1)" = list(E5, E1), "(4) vs (1)" = list(E4, E1),
              "(2) vs (1)" = list(E2, E1), "(5) vs (4)" = list(E5, E4))
dct <- t(sapply(pairs, function(x) {
  a <- x[[1]]; b <- x[[2]]
  s <- dep_cor_test(cor(DA, a), cor(DA, b), cor(a, b), n, "steiger1980")
  h <- dep_cor_test(cor(DA, a), cor(DA, b), cor(a, b), n, "hittner2003")
  c(steiger_z = s[["z"]], steiger_p = s[["p"]], hms_z = h[["z"]], hms_p = h[["p"]])
}))
dct <- cbind(dct, hms_p_holm = p.adjust(dct[, "hms_p"], "holm"))
cat("\nDependent-correlation tests (one-sided)\n"); print(round(dct, 4))

# ---- (D) Configuration (1) versus (5) (Table 5) --------------------------------
e1 <- E1 - DA; e5 <- E5 - DA
wt <- wilcox.test(abs(e1), abs(e5), paired = TRUE, alternative = "greater", exact = FALSE, correct = TRUE)
cat(sprintf("\nWilcoxon (one-sided, |e1| > |e5|): V = %.0f, p = %.3f\n", wt$statistic, wt$p.value))
loa <- function(e) mean(e) + c(-1, 1) * 1.96 * sd(e)
cat(sprintf("Bland-Altman LoA (1): %.2f to %.2f | (5): %.2f to %.2f\n",
            loa(e1)[1], loa(e1)[2], loa(e5)[1], loa(e5)[2]))
set.seed(2026); B <- 10000
bstat <- function(i) {
  dd <- DA[i]; a <- E1[i]; b <- E5[i]
  c(R1 = cor(a, dd), R5 = cor(b, dd), ME1 = mean(a - dd), ME5 = mean(b - dd),
    MAE1 = mean(abs(a - dd)), MAE5 = mean(abs(b - dd)),
    MRE1 = 100 * mean(abs(a - dd) / dd), MRE5 = 100 * mean(abs(b - dd) / dd))
}
bs <- t(replicate(B, bstat(sample.int(n, n, replace = TRUE))))
cat("Bootstrap 95% CIs (B = 10,000, seed 2026)\n")
print(round(t(apply(bs, 2, quantile, c(0.025, 0.975))), 2))

# ---- (E) Sensitivity analyses ----------------------------------------------------
variant <- function(PE = 0.95, truncate = TRUE) {
  s <- paste(deparse(AgeEstimationEx), collapse = "\n")
  s <- sub("P_E = 0.95", paste0("P_E = ", PE), s, fixed = TRUE)
  if (!truncate) {
    s <- gsub("P_E_Hd\\[P_E_Hd\\s*>\\s*1\\]\\s*(=|<-)\\s*1", "P_E_Hd <- P_E_Hd", s, perl = TRUE)
    s <- gsub("if\\s*\\(P0\\s*>\\s*1\\)", "if (FALSE)", s, perl = TRUE)
    s <- gsub("if\\s*\\(P_E_HdI\\[i\\]\\s*>\\s*1\\)", "if (FALSE)", s, perl = TRUE)
  }
  f <- eval(parse(text = s)); environment(f) <- globalenv(); f
}
P_br <- cbind(c(0.586, 0.011, 0.746, 0.212), c(0.409, 0.984, 0.251, 0.684),
              c(0.005, 0.005, 0.003, 0.104))
show_br <- function(lab, f) {
  a <- f(eo, 3.93, P_br); A <- a$Age.Adj.Evidence
  cat(sprintf("%-28s LR = %s | P(H|E) = %s | estimate = %.1f | LR(final) = %.1f\n", lab,
              paste(sprintf("%.2f", A[, "LR_Ev"]), collapse = "/"),
              paste(sprintf("%.2f", A[, "P_HpE"]), collapse = "/"),
              a$Adj.Estimated.Age[2], a$Adj.Estimated.Age[6]))
}
cat("\nSensitivity: Brazilian case (documented age 34 years)\n")
for (pe in c(0.95, 0.99, 0.999)) show_br(sprintf("P(E) = %s, truncated", pe), variant(pe))
show_br("P(E) = 0.95, no truncation", variant(0.95, FALSE))
run_v <- function(f, k) sapply(1:n, function(i) {
  P <- sapply(1:3, function(h) unlist(D[i, paste0("p", k, h)]))
  if (is.null(dim(P))) P <- matrix(P, 1)
  f(eo, D$RDT[i], P)$Adj.Estimated.Age[2] })
sens <- rbind(
  "(4) truncated"     = perf(run_v(variant(), c(2, 3, 4))),
  "(4) no truncation" = perf(run_v(variant(0.95, FALSE), c(2, 3, 4))),
  "(5) truncated"     = perf(run_v(variant(), c(2, 3, 4, 6))),
  "(5) no truncation" = perf(run_v(variant(0.95, FALSE), c(2, 3, 4, 6))))
cat("\nSensitivity: Congolese cases (N = 33)\n"); print(round(sens[, c("R","MAE","MRE","ME","slope","b25_34","b35_49","b50_59")], 2))
