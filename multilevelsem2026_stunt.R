# MULTILEVEL BAYESIAN SEM ANALYSIS
# STUNTING DETERMINANTS IN INDONESIA
# TRG UNHAS, 2026

library(blavaan)
library(readxl)
library(dplyr)
library(future)
plan(multisession)

setwd("~/multilevelsem")	# Direktory kerja
data <- read_excel("Multilevelsem2026.xlsx", sheet = 1)

head(data)
str(data)

#GROUP MEAN CENTERING (Variabel LEVEL 1)
data_centered <- data %>%
  group_by(Provinsi) %>%
  mutate(
    
    cbr_c = cbr - mean(cbr, na.rm=TRUE),
    tfr_c = tfr - mean(tfr, na.rm=TRUE),
    asfr1519_c = asfr1519 - mean(asfr1519, na.rm=TRUE),
    growth_c = growth - mean(growth, na.rm=TRUE),
    dependency_ratio_c = dependency_ratio - mean(dependency_ratio, na.rm=TRUE),
    
    poverty_kab_c = poverty_kab - mean(poverty_kab, na.rm=TRUE),
    unemployment_c = unemployment - mean(unemployment, na.rm=TRUE),
    ipm_kab_c = ipm_kab - mean(ipm_kab, na.rm=TRUE),
    
    sanitation_c = sanitation - mean(sanitation, na.rm=TRUE),
    water_c = water - mean(water, na.rm=TRUE),
    cpr_c = cpr - mean(cpr, na.rm=TRUE)
    
  ) %>%
  ungroup()

# STANDARDIZE VARIABLES
vars_to_scale <- c(
  "stunting",
  "cbr_c","tfr_c","asfr1519_c","growth_c","dependency_ratio_c",
  "poverty_kab_c","unemployment_c","ipm_kab_c",
  "sanitation_c","water_c","cpr_c",
  "poverty_prov","Kep_Pend"
)

data_centered[vars_to_scale] <- scale(data_centered[vars_to_scale])

# MULTILEVEL SEM MODEL

model <- '

# LEVEL 1 (WITHIN : Kab/Kota)
level: 1

TD  =~ cbr_c + tfr_c + dependency_ratio_c
KSE =~ poverty_kab_c + unemployment_c + ipm_kab_c
ALD =~ sanitation_c + water_c

KSE ~ TD
ALD ~ TD + KSE

stunting ~ TD + ALD + KSE

# LEVEL 2 (BETWEEN : Provinsi)
level: 2

stunting ~ poverty_prov + Kep_Pend
'

# JALANKAN BAYESIAN MULTILEVEL SEM
fit <- bsem(
  model,
  data = data_centered,
  cluster = "Provinsi",
  
  n.chains = 4,
  burnin = 4000,
  sample = 8000,
  dp = dpriors(
    lambda = "normal(0,.5)",
    beta   = "normal(0,.5)",
    theta  = "gamma(1,.5)",
    psi    = "gamma(1,.5)"
  )
)

summary(fit, standardized = TRUE)

library(lavaan)
parameterEstimates(fit, standardized = TRUE)	# estimasi parameter
blavInspect(fit, "rhat")	# cek konvergensi

# Tampilkan hasil
cat("\n===== DIRECT EFFECTS =====\n")
print(rbind(
  TD_on_Stunting   = summ(b_TD_stun),
  ALD_on_Stunting  = summ(b_ALD_stun),
  KSE_on_Stunting  = summ(b_KSE_stun),
  TD_on_ALD        = summ(b_TD_ALD),
  KSE_on_ALD       = summ(b_KSE_ALD),
  Poverty_on_Stunt = summ(b_pov_stun),
  Kepadatan_on_Stunt = summ(b_kep_stun)
))

cat("\n===== INDIRECT EFFECTS =====\n")
print(rbind(
  TD_ALD_Stunting   = summ(indirect_TD_ALD_stun),
  KSE_ALD_Stunting  = summ(indirect_KSE_ALD_stun)
))

cat("\n===== TOTAL EFFECTS =====\n")
print(rbind(
  TD_Total    = summ(total_TD),
  KSE_Total   = summ(total_KSE),
  Poverty_Total = summ(total_pov),
  Kepadatan_Total = summ(total_kep)
))


# Diagram full model
library(semPlot)
pdf("Structural_SEM_model.pdf", width=8, height=6)

semPaths(
  fit,
  what="std",
  style="lisrel",
  structural=TRUE,
  layout="spring",
  edge.label.cex=1.2,
  sizeLat=11,
  residuals=FALSE,
  intercepts=FALSE
)

dev.off()

#----------------------------------
# Evaluasi Konvergensi MCMC
#----------------------------------

library(coda)

# Ambil posterior samples
post <- blavInspect(fit, "mcmc")
mcmc_list <- as.mcmc.list(post)

# pilih parameter struktural utama
params <- c(
  "stunting~TD",
  "stunting~ALD",
  "stunting~KSE",
  "ALD~TD",
  "ALD~KSE",
  "stunting~poverty_prov.l2"
)

# TRACEPLOT
pdf("Traceplot_BSEM.pdf", width=8, height=6)
traceplot(mcmc_list[,params])
dev.off()

# DENSITY PLOT
pdf("Density_BSEM.pdf", width=8, height=6)
densplot(mcmc_list[,params])
dev.off()

# AUTOCORRELATION PLOT
pdf("Autocorrelation_BSEM.pdf", width=8, height=6)
autocorr.plot(mcmc_list[,params])
dev.off()

# GELMAN-RUBIN DIAGNOSTIC
gelman_result <- gelman.diag(mcmc_list[,params])
print(gelman_result)

# POSTERIOR INTERVAL (95% Credible Interval)
posterior_interval <- HPDinterval(mcmc_list[,params], prob=0.95)
print(posterior_interval)

# SUMMARY POSTERIOR
summary(mcmc_list[,params])


# Simpan hasil
# ================================
saveRDS(fit, "multilevel_sem_model.rds")
