options(echo = TRUE)

# 0. import package & Simulate data
set.seed(23903)
Packages = c(
  "ggplot2",
  "MASS",
  "dlmtree",
  "lubridate",
  "gridExtra",
  "mgcv",
  "tidyverse",
  "dplyr"
)
lapply(Packages, library, character.only = TRUE)

# Data setup
load("Data/dta_seongwon_hdlmm2.rda")

# Data variable selection, keep complete cases
hdlmm_data <- dta_seongwon_hdlmm %>%
  filter(EstGest >= 37) %>%
  filter(elev_feet_tract < 6000) %>%
  filter(Sex != "U") %>%
  dplyr::select(
    bwgaz,
    MatAge,
    MotherHeightIn,
    PriorWeight,
    MotherBMI,
    Income,
    MEduc,
    Marital2,
    PrenatalCare,
    Smk,
    race,
    hispanic,
    Sex,
    fipscoor,
    elev_feet_tract,
    MOC,
    YOC,
    starts_with("cmaq_pm25_"),
    starts_with("tmmx_")
  ) %>%
  drop_na()


# list with exposure data with front range
hdlmm_data_fr <- hdlmm_data %>%
  rename(Race = race) %>%
  rename(Hispanic = hispanic)

# Check sample size
nrow(hdlmm_data_fr)

# Scale with overall mean and st.dev
pm25_mtx <- hdlmm_data_fr %>%
  dplyr::select(starts_with("cmaq_pm25_")) %>%
  as.matrix() %>%
  log()
temp_mtx <- hdlmm_data_fr %>%
  dplyr::select(starts_with("tmmx_")) %>%
  as.matrix()


pm25_mtx <- pm25_mtx[, 1:37]
temp_mtx <- temp_mtx[, 1:37]


pm25_mtx_std <- (pm25_mtx - mean(pm25_mtx)) / sd(pm25_mtx)
temp_mtx_std <- (temp_mtx - mean(temp_mtx)) / sd(temp_mtx)

exposures_list_fr = list(
  pm25 = pm25_mtx_std,
  temp = temp_mtx_std
)

# Only in front range
hdlmm_data_fr <- hdlmm_data_fr %>%
  dplyr::select(
    bwgaz,
    MatAge,
    MotherHeightIn,
    PriorWeight,
    MotherBMI,
    Income,
    MEduc,
    Marital2,
    PrenatalCare,
    Smk,
    Race,
    Hispanic,
    Sex,
    fipscoor,
    elev_feet_tract,
    MOC,
    YOC
  ) %>%
  mutate(
    IncomeOrd = 1,
    IncomeOrd = ifelse(Income == "15_24k", 2, IncomeOrd),
    IncomeOrd = ifelse(Income == "25_34k", 3, IncomeOrd),
    IncomeOrd = ifelse(Income == "35_49k", 4, IncomeOrd),
    IncomeOrd = ifelse(Income == "50_74k", 5, IncomeOrd),
    IncomeOrd = ifelse(Income == ">75k", 6, IncomeOrd)
  ) %>%
  mutate(
    MEducOrd = 1,
    MEducOrd = ifelse(MEduc == "HSdeg", 2, MEducOrd),
    MEducOrd = ifelse(MEduc == "AssocDeg", 3, MEducOrd),
    MEducOrd = ifelse(MEduc == "CollegeDeg", 4, MEducOrd),
    MEducOrd = ifelse(MEduc == "AdvDeg", 5, MEducOrd)
  )
table(hdlmm_data_fr$Income, hdlmm_data_fr$IncomeOrd)
table(hdlmm_data_fr$MEduc, hdlmm_data_fr$MEducOrd)

# Fixed effect formula
fixed.effect <- as.formula(
  bwgaz ~
    MatAge +
      MotherHeightIn +
      PriorWeight +
      MotherBMI +
      Income +
      MEduc +
      Marital2 +
      PrenatalCare +
      Smk +
      Race +
      Hispanic +
      elev_feet_tract +
      as.factor(fipscoor) +
      as.factor(MOC) +
      as.factor(YOC)
)

# hdlmm model fit
hdlmm_fit <- dlmtree(
  formula = fixed.effect,
  data = hdlmm_data_fr,
  exposure.data = exposures_list_fr,
  tree.modifiers = c(
    "MatAge",
    "MotherBMI",
    "IncomeOrd",
    "MEducOrd",
    "Marital2",
    "PrenatalCare",
    "Smk",
    "Sex"
  ),
  family = "gaussian",
  n.trees = 20,
  n.burn = 2500,
  n.iter = 10000,
  n.thin = 10,
  mixture.interactions = "noself",
  shrinkage = "all", # all , exposures, trees
  dlm.type = "hdlmm",
  mixture.prior = 0.638,
  diagnostics = T
)

# Save the fitted values
saveRDS(hdlmm_fit, "fitRDS/hdlmm_pm25_ns_fit2_ordinal.RData")

# At-risk classification csv for further analysis
write.csv(hdlmm_fit$TreeStructs, "csv/TreeStructs_pm25_ns2_ordinal.csv")
