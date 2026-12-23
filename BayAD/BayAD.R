# =============================================================================
# BayAD - Bayesian Age-at-Death inference: analyses reported in the manuscript
#
# Before running this script, load the Supplementary Material workspace:
#   load("Supplementary_material_Complete_R_script_vf4.gz")
# It contains the functions AgeEstimation0x and AgeEstimationEx, the fitted
# reference model (eo) and the Congolese cases (DRCongo4).
# Requires the package cocor (install.packages("cocor"), only once).
# The remaining statistics and the sensitivity analyses are computed by
# "BayAD_additional_configurations.R", which loads the workspace itself.
# =============================================================================

# ---- Input check -------------------------------------------------------------
.need <- c("AgeEstimation0x", "AgeEstimationEx", "eo", "DRCongo4")
.miss <- .need[!vapply(.need, exists, logical(1))]
if (length(.miss) > 0)
  stop("Load the workspace first: load(\"Supplementary_material_Complete_R_script_vf4.gz\"). ",
       "Missing objects: ", paste(.miss, collapse = ", "))
if (is.null(eo[["dataok"]]) || is.null(DRCongo4[["Age"]]))
  stop("The objects in this session do not match the Supplementary Material ",
       "workspace. Clear the session (rm(list = ls())) and load ",
       "\"Supplementary_material_Complete_R_script_vf4.gz\".")

# --------------------------------------------------
# DATA INPUT - PERUVIAN CASE (original BayAD study)
# -----------------------------------
RDT = 1.54
AgeEstimation0x(eo,RDT)
# --------------------------------------------------
# DATA INPUT - BRAZILIAN CASE
# ---------------------------------
RDT=3.93

# P(H|E) for each source (rows: pubic symphysis 21-46, fourth rib 36-48,
# auricular surface/acetabulum 15-44, TA3-V1.0 26.5-55.1 years): mass of
# N(mu, sigma) in each hypothesis, conditional on age >= 20, with mu the
# midpoint and sigma = (upper - lower)/3.92 (Step 3)
P_Hp_E1 = c(0.586,0.011,0.746,0.212)
P_Hp_E2 = c(0.409,0.984,0.251,0.684)
P_Hp_E3 = c(0.005,0.005,0.003,0.104)

P_Hp_E = cbind(P_Hp_E1,P_Hp_E2,P_Hp_E3)

AgeEstimationEx(eo,RDT,P_Hp_E)

# --------------------------------------------
# CONGO: WITH ADDITIONAL INFORMATION FROM THE FIDB
# --------------------------------------------
res = NULL
for(i in 1:33){
  RDT = DRCongo4$RDT[i]
  ae = AgeEstimation0x(eo,RDT)
  EstAge = ae$Adj.Estimated.Age[1]
  AdjEstAge = ae$Adj.Estimated.Age[2]
  LR_Total = ae$RegBay[6]
  LR_Final = ae$Adj.Estimated.Age[6]
  ae_i = data.frame(EstAge,AdjEstAge,LR_Total,LR_Final)
  cred80 = ae$conditional.credibility.interval[1,]
  cred90 = ae$conditional.credibility.interval[2,]
  cred95 = ae$conditional.credibility.interval[3,]
  cred99 = ae$conditional.credibility.interval[4,]
  cred = t(rbind(cred80 = as.matrix(cred80),
                cred90 = as.matrix(cred90),
                cred95 = as.matrix(cred95),
                cred99 = as.matrix(cred99)))
  res = rbind(res,data.frame(ae_i,cred))
}
DRCongoF0 = data.frame(DRCongo4,res)

# -----------------------------------------------------------------
# CONGO: WITH ADDITIONAL INFORMATION FROM 3 TRAITS
# --------------------------------------------
P_Hp_E1 = data.frame(p21=DRCongo4$p21,
                     p31=DRCongo4$p31,
                     p41=DRCongo4$p41)
P_Hp_E2 = data.frame(p22=DRCongo4$p22,
                     p32=DRCongo4$p32,
                     p42=DRCongo4$p42)
P_Hp_E3 = data.frame(p23=DRCongo4$p23,
                     p33=DRCongo4$p33,
                     p43=DRCongo4$p43)

res = NULL
for(i in 1:33){
  RDT = DRCongo4$RDT[i]
  P_Hp_E = data.frame(P_Hp_E1 = t(P_Hp_E1[i,]),
                      P_Hp_E2 = t(P_Hp_E2[i,]),
                      P_Hp_E3 = t(P_Hp_E3[i,]))
  ae = AgeEstimationEx(eo,RDT,P_Hp_E)
  EstAge = ae$Adj.Estimated.Age[1]
  AdjEstAge = ae$Adj.Estimated.Age[2]
  LR_Total = ae$RegBay[6]
  LR_Final = ae$Adj.Estimated.Age[6]
  ae_i = data.frame(EstAge,AdjEstAge,LR_Total,LR_Final)
  cred80 = ae$conditional.credibility.interval[1,]
  cred90 = ae$conditional.credibility.interval[2,]
  cred95 = ae$conditional.credibility.interval[3,]
  cred99 = ae$conditional.credibility.interval[4,]
  cred = t(rbind(cred80 = as.matrix(cred80),
                cred90 = as.matrix(cred90),
                cred95 = as.matrix(cred95),
                cred99 = as.matrix(cred99)))
  res = rbind(res,data.frame(ae_i,cred))
}
DRCongo4F = data.frame(DRCongo4,res)

# -----------------------------------------------------------------
# CONGO: WITH ADDITIONAL INFORMATION from 3 traits + TA3
# -----------------------------------------------------
P_Hp_E1 = data.frame(p21=DRCongo4$p21,
                     p31=DRCongo4$p31,
                     p41=DRCongo4$p41,
                     p61=DRCongo4$p61)
P_Hp_E2 = data.frame(p22=DRCongo4$p22,
                     p32=DRCongo4$p32,
                     p42=DRCongo4$p42,
                     p62=DRCongo4$p62)
P_Hp_E3 = data.frame(p23=DRCongo4$p23,
                     p33=DRCongo4$p33,
                     p43=DRCongo4$p43,
                     p63=DRCongo4$p63)

res = NULL
for(i in 1:33){
  RDT = DRCongo4$RDT[i]
  P_Hp_E = data.frame(P_Hp_E1 = t(P_Hp_E1[i,]),
                      P_Hp_E2 = t(P_Hp_E2[i,]),
                      P_Hp_E3 = t(P_Hp_E3[i,]))
  ae = AgeEstimationEx(eo,RDT,P_Hp_E)
  EstAge = ae$Adj.Estimated.Age[1]
  AdjEstAge = ae$Adj.Estimated.Age[2]
  LR_Total = ae$RegBay[6]
  LR_Final = ae$Adj.Estimated.Age[6]
  ae_i = data.frame(EstAge,AdjEstAge,LR_Total,LR_Final)
  cred80 = ae$conditional.credibility.interval[1,]
  cred90 = ae$conditional.credibility.interval[2,]
  cred95 = ae$conditional.credibility.interval[3,]
  cred99 = ae$conditional.credibility.interval[4,]
  cred = t(rbind(cred80 = as.matrix(cred80),
                cred90 = as.matrix(cred90),
                cred95 = as.matrix(cred95),
                cred99 = as.matrix(cred99)))
  res = rbind(res,data.frame(ae_i,cred))
}
DRCongo4_TA3 = data.frame(DRCongo4,res)

# -----------------------------------------------------------------
# TABLE R, MAE and MRE
# ------------------
R1 = cor(DRCongoF0$Age,DRCongoF0$EstAge)
R2 = cor(DRCongoF0$Age,DRCongoF0$AdjEstAge)
R3 = cor(DRCongo4F$Age,DRCongo4F$AdjEstAge)
R4 = cor(DRCongo4_TA3$Age,DRCongo4_TA3$AdjEstAge)
MAE1 = mean(abs((DRCongoF0$Age-DRCongoF0$EstAge)))
MRE1 = mean(abs((DRCongoF0$Age-DRCongoF0$EstAge)/DRCongoF0$Age))*100
MAE2 = mean(abs((DRCongoF0$Age-DRCongoF0$AdjEstAge)))
MRE2 = mean(abs((DRCongoF0$Age-DRCongoF0$AdjEstAge)/DRCongoF0$Age))*100
MAE3 = mean(abs((DRCongo4F$Age-DRCongo4F$AdjEstAge)))
MRE3 = mean(abs((DRCongo4F$Age-DRCongo4F$AdjEstAge)/DRCongo4F$Age))*100
MAE4 = mean(abs((DRCongo4_TA3$Age-DRCongo4_TA3$AdjEstAge)))
MRE4 = mean(abs((DRCongo4_TA3$Age-DRCongo4_TA3$AdjEstAge)/DRCongo4_TA3$Age))*100
R = rbind(R1,R2,R3,R4); 
MAE = rbind(MAE1,MAE2,MAE3,MAE4); MRE = rbind(MRE1,MRE2,MRE3,MRE4)

table.stat = cbind(R,MAE,MRE)
colnames(table.stat) = c("R","MAE","MRE %")
rownames(table.stat) = c("RegBay","RegBay + FIDBv3",
                         "RegBay + FIDBv3 + 3 methods",
                         "RegBay + FIDBv3 + 3 methods + TA3")
table.stat
# -----------------------------------------------------------------
# SCATTER PLOT
# --------------------
# 1. Compute R, MAE and MRE for each plot (na.rm = TRUE avoids problems if there are NAs)
R1   <- cor(DRCongoF0$Age, DRCongoF0$EstAge, use = "complete.obs")
MAE1 <- mean(abs(DRCongoF0$Age - DRCongoF0$EstAge), na.rm = TRUE)
MRE1 <- mean(abs((DRCongoF0$Age - DRCongoF0$EstAge) / DRCongoF0$Age), na.rm = TRUE) * 100

R2   <- cor(DRCongoF0$Age, DRCongoF0$AdjEstAge, use = "complete.obs")
MAE2 <- mean(abs(DRCongoF0$Age - DRCongoF0$AdjEstAge), na.rm = TRUE)
MRE2 <- mean(abs((DRCongoF0$Age - DRCongoF0$AdjEstAge) / DRCongoF0$Age), na.rm = TRUE) * 100

R3   <- cor(DRCongo4F$Age, DRCongo4F$AdjEstAge, use = "complete.obs")
MAE3 <- mean(abs(DRCongo4F$Age - DRCongo4F$AdjEstAge), na.rm = TRUE)
MRE3 <- mean(abs((DRCongo4F$Age - DRCongo4F$AdjEstAge) / DRCongo4F$Age), na.rm = TRUE) * 100

R4   <- cor(DRCongo4_TA3$Age, DRCongo4_TA3$AdjEstAge, use = "complete.obs")
MAE4 <- mean(abs(DRCongo4_TA3$Age - DRCongo4_TA3$AdjEstAge), na.rm = TRUE)
MRE4 <- mean(abs((DRCongo4_TA3$Age - DRCongo4_TA3$AdjEstAge) / DRCongo4_TA3$Age), na.rm = TRUE) * 100

# 2. Save original settings and split the screen into 2x2
dev.new()
op <- par(no.readonly = TRUE)
par(mfrow = c(2, 2))

# Plot 1
plot(DRCongoF0$Age, DRCongoF0$EstAge, pch = 16,
     xlab = "Actual Age", ylab = "RegBay",
     xlim = c(20, 80), ylim = c(20, 80))
abline(0, 1)
legend("topleft", bty = "n", text.font = 2,
       legend = c(paste0("R = ", round(R1, 3)),
                  paste0("MAE = ", round(MAE1, 2)),
                  paste0("MRE = ", round(MRE1, 2), "%")))

# Plot 2
plot(DRCongoF0$Age, DRCongoF0$AdjEstAge, pch = 16,
     xlab = "Actual Age", ylab = "RegBay + FIDBv3",
     xlim = c(20, 80), ylim = c(20, 80))
abline(0, 1)
legend("topleft", bty = "n", text.font = 2,
       legend = c(paste0("R = ", round(R2, 3)),
                  paste0("MAE = ", round(MAE2, 2)),
                  paste0("MRE = ", round(MRE2, 2), "%")))

# Plot 3
plot(DRCongo4F$Age, DRCongo4F$AdjEstAge, pch = 16,
     xlab = "Actual Age", ylab = "RegBay + FIDBv3 + 3 methods",
     xlim = c(20, 80), ylim = c(20, 80))
abline(0, 1)
legend("topleft", bty = "n", text.font = 2,
       legend = c(paste0("R = ", round(R3, 3)),
                  paste0("MAE = ", round(MAE3, 2)),
                  paste0("MRE = ", round(MRE3, 2), "%")))

# Plot 4
plot(DRCongo4_TA3$Age, DRCongo4_TA3$AdjEstAge, pch = 16,
     xlab = "Actual Age", ylab = "RegBay + FIDBv3 + 3 methods + TA3",
     xlim = c(20, 80), ylim = c(20, 80))
abline(0, 1)
legend("topleft", bty = "n", text.font = 2,
       legend = c(paste0("R = ", round(R4, 3)),
                  paste0("MAE = ", round(MAE4, 2)),
                  paste0("MRE = ", round(MRE4, 2), "%")))

# 3. Restore original settings
par(op)

# ------------------------------------------------------------------------------
# Estimation: RegBay, RegBay + FIDBv3, RegBay + FIDBv3 + 3 methods
# RegBay + FIDBv3 + 3 methods + TA3

table4 = data.frame(DRCongoF0$EstAge,
                    DRCongoF0$AdjEstAge,
                    DRCongo4F$AdjEstAge,
                    DRCongo4_TA3$AdjEstAge,
                    DRCongo4_TA3$LR_Total,
                    DRCongo4_TA3$LR_Final)
# ------------------------------------------------------------------------------
# Use tests for overlapping dependent correlations, 
# such as Williams / Hotelling / Hittner-May-Silver-Steiger
# install.packages("cocor")   # only once
library(cocor)
# r.jk = r_xy, r.jh = r_xz, r.kh = r_yz

c(cor(DRCongo4_TA3$Age,DRCongo4_TA3$EstAge),
  cor(DRCongo4_TA3$Age,DRCongo4_TA3$AdjEstAge),
  cor(DRCongo4_TA3$EstAge,DRCongo4_TA3$AdjEstAge))
r_xy = cor(DRCongo4_TA3$Age,DRCongo4_TA3$EstAge)
r_xz = cor(DRCongo4_TA3$Age,DRCongo4_TA3$AdjEstAge)
r_yz = cor(DRCongo4_TA3$EstAge,DRCongo4_TA3$AdjEstAge)

cocor.dep.groups.overlap(r.jk = r_xz, r.jh = r_xy, r.kh = r_yz, n = 33,
                         alternative = "greater")

# ------------------------------------------------------------