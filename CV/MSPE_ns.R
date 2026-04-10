options(echo = TRUE)

renv::load("~/HDLMM_Analysis")


getwd()

# Simulation number & seed
args <- commandArgs(trailingOnly = TRUE)
print(args)
simnum <- as.numeric(args[1])
print(simnum)
set.seed(seed = simnum * 919)

## main code goes here
# 0. import package & Simulate data
Packages = c(
  "ggplot2",
  "MASS",
  "dlmtree",
  "lubridate",
  "gridExtra",
  "mgcv",
  "tidyverse"
)
lapply(Packages, library, character.only = TRUE)

# Scaling for MSPE training / testing
scale_exp <- function(exp_data) {
  return((exp_data - mean(exp_data)) / sd(exp_data))
}

# Data setup ---------------------------------------------------------------------------------------
load("../Data/dta_seongwon_hdlmm2.rda")

# Data variable selection, keep complete cases
hdlmm_data <- dta_seongwon_hdlmm %>%
  filter(EstGest >= 37) %>%
  filter(elev_feet_tract < 6000) %>%
  filter(Sex != "U") %>%
  select(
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


# list with exposure data
exposures_list = list(
  pm25 = hdlmm_data %>% select(starts_with("cmaq_pm25_")) %>% as.matrix(),
  temp = hdlmm_data %>% select(starts_with("tmmx_")) %>% as.matrix()
)

# list with exposure data with front range
hdlmm_data_fr <- hdlmm_data %>%
  rename(Race = race) %>%
  rename(Hispanic = hispanic)

# Scale with overall mean and st.dev
pm25_mtx <- hdlmm_data_fr %>%
  select(starts_with("cmaq_pm25_")) %>%
  as.matrix() %>%
  log()
temp_mtx <- hdlmm_data_fr %>% select(starts_with("tmmx_")) %>% as.matrix()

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
  select(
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
    YOC,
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


# Check sample size
nrow(hdlmm_data_fr)


# Create train / testing sets ----------------------------------------------------
test_idx <- sample(1:nrow(hdlmm_data_fr), 10000)


# training
training_cov <- hdlmm_data_fr[-test_idx, ]
training_exp <- list(
  pm25 = exposures_list_fr$pm25[-test_idx, ],
  temp = exposures_list_fr$temp[-test_idx, ]
)

# testing
testing_cov <- hdlmm_data_fr[test_idx, ]
testing_exp <- list(
  pm25 = exposures_list_fr$pm25[test_idx, ],
  temp = exposures_list_fr$temp[test_idx, ]
)

mspe_add = c()


# Fixed effect formula -----------------------------------------------------------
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
fit <- dlmtree(
  formula = fixed.effect,
  data = training_cov,
  exposure.data = training_exp,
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
  n.burn = 500,
  n.iter = 1000,
  n.thin = 1,
  # n.burn = 2500,
  # n.iter = 10000,
  # n.thin = 10,
  mixture.interactions = "noself",
  shrinkage = "all", # all , exposures, trees
  dlm.type = "hdlmm",
  diagnostics = T
)

# Validation
pred_y <- predict.dlmtree(fit, testing_cov, testing_exp)
rmse_add <- mean((testing_cov$bwgaz - pred_y$y)^2)
mspe_add <- c(mspe_add, rmse_add)

# Return
output_df <- data.frame(SimNum = simnum, Method = "None", mspe = mean(mspe_add))

write.table(
  output_df,
  file = paste0("/Output/mspe_add_", simnum, ".txt"),
  row.names = FALSE,
  col.names = FALSE,
  sep = ","
)


warnings()
