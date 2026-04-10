# Author: Seongwon Im
#
# Description: This R script creates CATE and GATE plot used in the main text

# ----------------------------------------------------------------------------------------
# Setup
# ----------------------------------------------------------------------------------------
library(tidyverse)
library(dlmtree)
library(tools)
library(patchwork)
library(scales)
set.seed(762123)
`%notin%` <- Negate(`%in%`)

sub_exp <- "temp"

# ----------------------------------------------------------------------------------------
# HDLMM Data analysis
# ----------------------------------------------------------------------------------------
# select data for appropriate model
# fit <- readRDS("fitRDS/hdlmm_pm25_ns_fit2_ordinal.RData")
fit <- readRDS("fitRDS/hdlmm_pm25_add_fit2_ordinal.RData")


p_hist_1 <-
  ggplot(fit$data, aes(bwgaz)) +
  geom_histogram(fill = NA, color = "black") +
  theme_bw() +
  xlab("BWGAZ") +
  scale_y_continuous(
    labels = scales::label_number(scale = 1e-3, suffix = "k")
  ) +
  ylab("Count (thousands)")

p_hist_2 <-
  ggplot(fit$data, aes(MatAge)) +
  geom_histogram(fill = NA, color = "black") +
  theme_bw() +
  xlab("Maternal Age") +
  scale_y_continuous(
    labels = scales::label_number(scale = 1e-3, suffix = "k")
  ) +
  ylab("Count (thousands)")

p_hist_3 <-
  ggplot(fit$data, aes(MotherHeightIn)) +
  geom_histogram(fill = NA, color = "black") +
  theme_bw() +
  xlab("Maternal Height") +
  scale_y_continuous(
    labels = scales::label_number(scale = 1e-3, suffix = "k")
  ) +
  ylab("Count (thousands)")

p_hist_4 <-
  ggplot(fit$data, aes(PriorWeight)) +
  geom_histogram(fill = NA, color = "black") +
  theme_bw() +
  xlab("Maternal Weight") +
  scale_y_continuous(
    labels = scales::label_number(scale = 1e-3, suffix = "k")
  ) +
  ylab("Count (thousands)")

p_hist_5 <-
  ggplot(fit$data, aes(MotherBMI)) +
  geom_histogram(fill = NA, color = "black") +
  theme_bw() +
  xlab("Maternal BMI") +
  scale_y_continuous(
    labels = scales::label_number(scale = 1e-3, suffix = "k")
  ) +
  ylab("Count (thousands)")

p_hist_6 <-
  ggplot(fit$data, aes(Income)) +
  geom_bar(fill = NA, color = "black") +
  theme_bw() +
  xlab("Income") +
  scale_y_continuous(
    labels = scales::label_number(scale = 1e-3, suffix = "k")
  ) +
  ylab("Count (thousands)")

p_hist_7 <-
  ggplot(fit$data, aes(MEduc)) +
  geom_bar(fill = NA, color = "black") +
  theme_bw() +
  xlab("Maternal Education") +
  scale_y_continuous(
    labels = scales::label_number(scale = 1e-3, suffix = "k")
  ) +
  ylab("Count (thousands)")

p_hist_8 <-
  ggplot(fit$data, aes(Marital2)) +
  geom_bar(fill = NA, color = "black") +
  theme_bw() +
  xlab("Marital Status") +
  scale_y_continuous(
    labels = scales::label_number(scale = 1e-3, suffix = "k")
  ) +
  ylab("Count (thousands)")

p_hist_9 <-
  ggplot(fit$data, aes(PrenatalCare)) +
  geom_bar(fill = NA, color = "black") +
  theme_bw() +
  xlab("Prenatal Care") +
  scale_y_continuous(
    labels = scales::label_number(scale = 1e-3, suffix = "k")
  ) +
  ylab("Count (thousands)")

p_hist_10 <-
  ggplot(fit$data, aes(Sex)) +
  geom_bar(fill = NA, color = "black") +
  theme_bw() +
  xlab("Child Sex") +
  scale_y_continuous(
    labels = scales::label_number(scale = 1e-3, suffix = "k")
  ) +
  ylab("Count (thousands)")

p_hist_11 <-
  ggplot(fit$data, aes(Smk)) +
  geom_bar(fill = NA, color = "black") +
  theme_bw() +
  xlab("Smoking") +
  scale_y_continuous(
    labels = scales::label_number(scale = 1e-3, suffix = "k")
  ) +
  ylab("Count (thousands)")

p_hist_12 <-
  ggplot(fit$data, aes(elev_feet_tract)) +
  geom_histogram(fill = NA, color = "black") +
  theme_bw() +
  xlab("Elevation") +
  scale_y_continuous(
    labels = scales::label_number(scale = 1e-3, suffix = "k")
  ) +
  ylab("Count (thousands)")

p_hist_13 <-
  ggplot(fit$data, aes(MOC)) +
  geom_bar(fill = NA, color = "black") +
  theme_bw() +
  xlab("Month of Conception") +
  scale_y_continuous(
    labels = scales::label_number(scale = 1e-3, suffix = "k")
  ) +
  scale_x_continuous(breaks = c(1:12)) +
  ylab("Count (thousands)")

p_hist_14 <-
  ggplot(fit$data, aes(YOC)) +
  geom_bar(fill = NA, color = "black") +
  theme_bw() +
  xlab("Year of Conception") +
  scale_y_continuous(
    labels = scales::label_number(scale = 1e-3, suffix = "k")
  ) +
  ylab("Count (thousands)")


pdf("PublicationFigures/data_histograms.pdf", height = 14, width = 12)
print(
  (p_hist_1 + p_hist_2 + p_hist_3) /
    (p_hist_4 + p_hist_5 + p_hist_6) /
    (p_hist_7 + p_hist_8 + p_hist_9) /
    (p_hist_10 + p_hist_11 + p_hist_12) /
    (p_hist_13 + p_hist_14 + plot_spacer())
)
dev.off()


# ----------------------------------------------------------------------------------------
# get PIPs
# ----------------------------------------------------------------------------------------

pip(fit, type = 1)
pip(fit, type = 2)

colMeans(fit$expCount != 0)
# top PIPs are MatAge, MotherBMI, Income
# interactions: MatAge x Income

# ----------------------------------------------------------------------------------------
# Functions for weighted subgroup DLM effect
# ----------------------------------------------------------------------------------------

plotDLM <- function(estDLM_data, groups = 1, exp_y) {
  # Sample size
  n_text <- data.frame(
    group = names(estDLM_data$n),
    n = paste0(
      "n = ",
      format(unlist(estDLM_data$n), big.mark = ",", trim = TRUE)
    )
  )
  n_text$group <- factor(n_text$group, levels = n_text$group)

  if (groups == 2) {
    estDLM_data$plotData$grp1 <- sapply(
      strsplit(estDLM_data$plotDat$group, " & "),
      function(g) g[1]
    )
    estDLM_data$plotData$grp2 <- sapply(
      strsplit(estDLM_data$plotDat$group, " & "),
      function(g) g[2]
    )

    # Order for nice facet_wrap
    estDLM_data$plotData$grp1 <- factor(
      estDLM_data$plotData$grp1,
      levels = unique(estDLM_data$plotData$grp1)
    )
    estDLM_data$plotData$grp2 <- factor(
      estDLM_data$plotData$grp2,
      levels = unique(estDLM_data$plotData$grp2)
    )

    # Sample size
    n_text <- data.frame(
      grp1 = rep(
        sort(unique(estDLM_data$plotData$grp1)),
        each = length(unique(estDLM_data$plotData$grp2))
      ),
      grp2 = rep(
        sort(unique(estDLM_data$plotData$grp2)),
        length(unique(estDLM_data$plotData$grp1))
      ),
      n = paste0(
        "n = ",
        format(unlist(estDLM_data$n), big.mark = ",", trim = TRUE)
      )
    )
  }

  # Order for nice facet_wrap
  # estDLM_data$plotData$group <- toTitleCase(sub(".*=\\s", "", estDLM_data$plotData$group))
  estDLM_data$plotData$group <- factor(
    estDLM_data$plotData$group,
    levels = names(estDLM_data$n)
  )

  # Plot
  p <- ggplot(estDLM_data$plotData) +
    geom_hline(yintercept = 0, color = "red") +
    geom_ribbon(
      aes(x = as.numeric(time - 1), ymin = lower, ymax = upper),
      fill = "grey",
      alpha = .5
    ) +
    geom_line(aes(x = as.numeric(time - 1), y = est)) +
    facet_wrap(~group)
  if (groups == 2) {
    p <- p +
      facet_grid(grp1 ~ grp2) +
      geom_text(
        size = 4,
        data = n_text,
        mapping = aes(x = -Inf, y = -Inf, label = n), # Set x and y to -Inf
        hjust = -0.1, # Adjust horizontal justification for left alignment
        vjust = -0.75 # Adjust vertical justification for bottom alignment
      )
  } else {
    p <- p +
      facet_wrap(~group) + # , labeller = label_parsed
      geom_text(
        size = 4,
        data = n_text,
        mapping = aes(x = -Inf, y = -Inf, label = n), # Set x and y to -Inf
        hjust = -0.1, # Adjust horizontal justification for left alignment
        vjust = -0.75 # Adjust vertical justification for bottom alignment
      )
  }

  exp_y_label <- ifelse(
    exp_y == "pm25",
    expression("Difference in BWGAZ for\n1 SD difference in log PM"[2.5]),
    "Difference in BWGAZ for \n1SD difference in temperature"
  )

  p <- p +
    theme_bw(base_size = 14) +
    scale_x_continuous(expand = c(0, 0)) +
    labs(x = "Gestational week", y = exp_y_label) +
    #ylim(c(-0.007, 0.005)) # pm supp
    ylim(c(-0.0035, 0.002)) # pm
  #ylim(c(-0.0009, 0.0007)) # temp
  p
}


# ----------------------------------------------------------------------------------------
# Functions for weighted subgroup DLM effect
# ----------------------------------------------------------------------------------------

createGrpIdx <- function(model, data, mod1) {
  m1 <- which(model$modNames == mod1)

  # For specifying the splitting point
  m1sp <- model$modSplitValRef[[m1]]
  if (mod1 == "MatAge") {
    m1sp <- 25 ####### UPDATE HERE to specify split points #######
    # m1sp <- model$modSplitValRef[[m1]]       ####### UPDATE HERE (Use for all split subgroups) #######
  } else if (mod1 == "MotherBMI") {
    m1sp <- c(23, 34) ####### UPDATE HERE to specify split points #######
    # m1sp <- model$modSplitValRef[[m1]]       ####### UPDATE HERE (Use for all split subgroups) #######
  } else if (mod1 == "IncomeOrd") {
    m1sp <- c(3.5) ####### UPDATE HERE to specify split points #######
    # m1sp <- model$modSplitValRef[[m1]]       ####### UPDATE HERE (Use for all split subgroups) #######
  } else {
    m1sp <- model$modSplitValRef[[m1]]
  }

  m1num <- model$modIsNum[m1]
  if (model$modIsNum[m1]) {
    grp1_idx <- lapply(1:(length(m1sp) + 1), function(i) {
      if (i == 1) {
        which(data[[mod1]] < m1sp[i])
      } else if (i <= length(m1sp)) {
        which(data[[mod1]] >= m1sp[i - 1] & data[[mod1]] < m1sp[i])
      } else {
        which(data[[mod1]] >= m1sp[i - 1])
      }
    })
    names(grp1_idx) <- sapply(1:(length(m1sp) + 1), function(i) {
      if (i == 1) {
        paste0(mod1, " < ", round(m1sp[i], 2))
      } else if (i <= length(m1sp)) {
        paste0(
          mod1,
          " in [",
          round(m1sp[i - 1], 2),
          ", ",
          round(m1sp[i], 2),
          ")"
        )
      } else {
        paste0(mod1, " >= ", round(m1sp[i - 1], 2))
      }
    })
  } else {
    grp1_idx <- lapply(m1sp, function(s) {
      which(data[[mod1]] == s)
    })
    names(grp1_idx) <- sapply(m1sp, function(s) {
      paste0(mod1, " = ", s)
    })
  }
  return(grp1_idx)
}


createGrpIdx_all <- function(model, data, mod1) {
  m1 <- which(model$modNames == mod1)

  # For specifying the splitting point
  m1sp <- model$modSplitValRef[[m1]]
  if (mod1 == "MatAge") {
    m1sp <- unique(round(splitpoints(fit, var = "MatAge")$location)) ####### UPDATE HERE to specify split points #######
    # m1sp <- model$modSplitValRef[[m1]]       ####### UPDATE HERE (Use for all split subgroups) #######
  } else if (mod1 == "MotherBMI") {
    m1sp <- unique(round(splitpoints(fit, var = "MotherBMI")$location)) ####### UPDATE HERE to specify split points #######
    # m1sp <- model$modSplitValRef[[m1]]       ####### UPDATE HERE (Use for all split subgroups) #######
  } else if (mod1 == "IncomeOrd") {
    m1sp <- c(1:5) + 0.5 ####### UPDATE HERE to specify split points #######
    # m1sp <- model$modSplitValRef[[m1]]       ####### UPDATE HERE (Use for all split subgroups) #######
  } else if (mod1 == "MEducOrd") {
    m1sp <- c(1:4) + 0.5 ####### UPDATE HERE to specify split points #######
    # m1sp <- model$modSplitValRef[[m1]]       ####### UPDATE HERE (Use for all split subgroups) #######
  } else {
    m1sp <- model$modSplitValRef[[m1]]
  }

  m1num <- model$modIsNum[m1]
  if (model$modIsNum[m1]) {
    grp1_idx <- lapply(1:(length(m1sp) + 1), function(i) {
      if (i == 1) {
        which(data[[mod1]] < m1sp[i])
      } else if (i <= length(m1sp)) {
        which(data[[mod1]] >= m1sp[i - 1] & data[[mod1]] < m1sp[i])
      } else {
        which(data[[mod1]] >= m1sp[i - 1])
      }
    })
    names(grp1_idx) <- sapply(1:(length(m1sp) + 1), function(i) {
      if (i == 1) {
        paste0(mod1, " < ", round(m1sp[i], 2))
      } else if (i <= length(m1sp)) {
        paste0(
          mod1,
          " in [",
          round(m1sp[i - 1], 2),
          ", ",
          round(m1sp[i], 2),
          ")"
        )
      } else {
        paste0(mod1, " >= ", round(m1sp[i - 1], 2))
      }
    })
  } else {
    grp1_idx <- lapply(m1sp, function(s) {
      which(data[[mod1]] == s)
    })
    names(grp1_idx) <- sapply(m1sp, function(s) {
      paste0(mod1, " = ", s)
    })
  }
  return(grp1_idx)
}


create2GrpIdx <- function(model, data, mod1, mod2) {
  grp1_idx <- createGrpIdx(model, data, mod1)
  grp2_idx <- createGrpIdx(model, data, mod2)
  comb_idx <- list()
  for (i in 1:length(grp1_idx)) {
    for (j in 1:length(grp2_idx)) {
      comb_idx[[paste0(names(grp1_idx)[i], " & ", names(grp2_idx)[j])]] <-
        intersect(grp1_idx[[i]], grp2_idx[[j]])
    }
  }

  return(comb_idx)
}

# ----------------------------------------------------------------------------------------
# Supplemental material
# Split points (1200 x 900)
# ----------------------------------------------------------------------------------------

age_splits <-
  splitpoints(fit, var = "MatAge")

age_splits %>% arrange(-proportion) %>% head()

age_split <- ggplot(age_splits, aes(x = location, y = proportion)) +
  geom_bar(stat = "identity", fill = "darkgrey") +
  theme_minimal(base_size = 26) +
  #theme(plot.title = element_text(hjust = 0.5)) +
  labs(x = "Split location", y = "Proportion")


MotherBMI_splits <-
  splitpoints(fit, var = "MotherBMI") %>%
  mutate(location = round(location)) %>%
  group_by(location) %>%
  summarise(proportion = sum(proportion))

MotherBMI_splits %>% arrange(-proportion) %>% head()

bmi_split <- ggplot(MotherBMI_splits, aes(x = location, y = proportion)) +
  geom_bar(stat = "identity", fill = "darkgrey") +
  theme_minimal(base_size = 26) +
  #theme(plot.title = element_text(hjust = 0.5)) +
  labs(x = "Split location", y = "Proportion") +
  theme(axis.text.x = element_text(angle = 40, vjust = 1, hjust = 1))


income_splits <-
  splitpoints(fit, var = "IncomeOrd")

income_splits %>% arrange(-proportion) %>% head()

income_split <- ggplot(income_splits, aes(x = location, y = proportion)) +
  geom_bar(stat = "identity", fill = "darkgrey") +
  theme_minimal(base_size = 26) +
  #theme(plot.title = element_text(hjust = 0.5)) +
  labs(x = "Split location", y = "Proportion")


edu_splits <-
  splitpoints(fit, var = "MEducOrd")

edu_splits %>% arrange(-proportion) %>% head()

edu_split <- ggplot(edu_splits, aes(x = location, y = proportion)) +
  geom_bar(stat = "identity", fill = "darkgrey") +
  theme_minimal(base_size = 26) +
  #theme(plot.title = element_text(hjust = 0.5)) +
  labs(x = "Split location", y = "Proportion")


pdf(
  paste0("PublicationFigures/", sub_exp, "/", sub_exp, "_age_split.pdf"),
  height = 5,
  width = 5
)
print(age_split)
dev.off()
pdf(
  paste0("PublicationFigures/", sub_exp, "/", sub_exp, "_income_split.pdf"),
  height = 5,
  width = 5
)
print(income_split)
dev.off()

pdf(
  paste0("PublicationFigures/", sub_exp, "/", sub_exp, "_bmi_split.pdf"),
  height = 5,
  width = 5
)
print(bmi_split)
dev.off()


# age_split
# bmi_split
# income_split

# ----------------------------------------------------------------------------------------
# Subgroup figures
# ----------------------------------------------------------------------------------------

# --------------------------
# Maternal age for PM2.5
sub_mod1 <- "MatAge"

# grouping
grpDLM <- estDLM(
  fit,
  fit$data[complete.cases(fit$data), ],
  exposure = sub_exp,
  createGrpIdx(fit, fit$data[complete.cases(fit$data), ], sub_mod1),
  verbose = F
)


### Age label when splitting at 25 ###
age.label <- c("Age < 25", "25 \u2264 Age") # Label
names(age.label) <- c("MatAge < 25", "MatAge >= 25") # Actual values


# GATE plot (1600 x 800)
grp_age_p <- plotDLM(grpDLM, exp_y = sub_exp) +
  facet_wrap(~group, ncol = 2, labeller = labeller(group = age.label)) +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(legend.title = element_blank()) +
  theme(
    axis.title.y = element_text(margin = margin(t = 0, r = 0, b = 0, l = 10)) # Adjust 'r' (right) for more space
  )


grpDLM$plotData %>% filter(upper < 0)


pdf(
  paste0("PublicationFigures/", sub_exp, "/", sub_exp, "_main_age.pdf"),
  height = 3,
  width = 4
)
print(grp_age_p)
dev.off()


# --------------------------
# Maternal age for PM2.5 all groups
sub_mod1 <- "MatAge"

# grouping
grpDLM <- estDLM(
  fit,
  fit$data[complete.cases(fit$data), ],
  exposure = sub_exp,
  createGrpIdx_all(fit, fit$data[complete.cases(fit$data), ], sub_mod1),
  verbose = F
)


# GATE plot (1600 x 800)
grp_age_p <- plotDLM(grpDLM, exp_y = sub_exp) +
  facet_wrap(~group) + #, labeller = labeller(group = age.label)) +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(legend.title = element_blank()) +
  theme(
    axis.title.y = element_text(margin = margin(t = 0, r = 0, b = 0, l = 10)) # Adjust 'r' (right) for more space
  )


grpDLM$plotData %>% filter(upper < 0)


pdf(
  paste0("PublicationFigures/", sub_exp, "/", sub_exp, "_main_age_all.pdf"),
  height = 8,
  width = 12
)
print(grp_age_p)
dev.off()


# --------------------------
# Income age for PM2.5
sub_mod1 <- "IncomeOrd"


# grouping
grpDLM <- estDLM(
  fit,
  fit$data[complete.cases(fit$data), ],
  exposure = sub_exp,
  createGrpIdx_all(fit, fit$data[complete.cases(fit$data), ], sub_mod1),
  verbose = F
)


income.label <- c(
  "Income < 15k",
  "Income in [15k, 25k)",
  "Income in [25k, 35k)",
  "Income in [35k, 50k)",
  "Income in [50k, 75k)",
  "Income >= 75k"
) # Label
names(income.label) <- c(
  "IncomeOrd < 1.5",
  "IncomeOrd in [1.5, 2.5)",
  "IncomeOrd in [2.5, 3.5)",
  "IncomeOrd in [3.5, 4.5)",
  "IncomeOrd in [4.5, 5.5)",
  "IncomeOrd >= 5.5"
) # Actual values
# grpDLM$plotData$group = factor(grpDLM$plotData$group, levels=c( "<15k", "15_24k", "25_34k", "35_49k", "50_74k", ">75k"))

# GATE plot (1600 x 800)
grp_income_p <- plotDLM(grpDLM, exp_y = sub_exp) +
  facet_wrap(~group, ncol = 6, labeller = labeller(group = income.label)) +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(legend.title = element_blank()) +
  theme(
    axis.title.y = element_text(margin = margin(t = 0, r = 0, b = 0, l = 10)) # Adjust 'r' (right) for more space
  )

pdf(
  paste0("PublicationFigures/", sub_exp, "/", sub_exp, "_main_income.pdf"),
  height = 3,
  width = 10
)
print(grp_income_p)
dev.off()


# --------------------------
# Maternal age for PM2.5 all groups
sub_mod1 <- "MatAge"

# grouping
grpDLM <- estDLM(
  fit,
  fit$data[complete.cases(fit$data), ],
  exposure = sub_exp,
  createGrpIdx_all(fit, fit$data[complete.cases(fit$data), ], sub_mod1),
  verbose = F
)


# GATE plot (1600 x 800)
grp_age_p <- plotDLM(grpDLM, exp_y = sub_exp) +
  facet_wrap(~group) + #, labeller = labeller(group = age.label)) +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(legend.title = element_blank()) +
  theme(
    axis.title.y = element_text(margin = margin(t = 0, r = 0, b = 0, l = 10)) # Adjust 'r' (right) for more space
  )


grpDLM$plotData %>% filter(upper < 0)


pdf(
  paste0("PublicationFigures/", sub_exp, "/", sub_exp, "_main_age_all.pdf"),
  height = 8,
  width = 12
)
print(grp_age_p)
dev.off()


# --------------------------
# MotherBMI for PM2.5
sub_mod1 <- "MotherBMI"

# grouping
grpDLM <- estDLM(
  fit,
  fit$data[complete.cases(fit$data), ],
  exposure = sub_exp,
  createGrpIdx(fit, fit$data[complete.cases(fit$data), ], sub_mod1),
  verbose = F
)

# # plotting facet label
# bmi.label <- gsub("Mother", "", names(grpDLM$n))  # Label
# bmi.label <- c(bmi.label[1:(length(bmi.label)-1)], "37.8 \u2264 BMI")
# names(bmi.label) <- names(grpDLM$n) # Actual values

bmi.label <- c("BMI < 23", "BMI in [23, 34)", "34 \u2264 BMI") # Label
names(bmi.label) <- c(
  "MotherBMI < 23",
  "MotherBMI in [23, 34)",
  "MotherBMI >= 34"
) # Actual values

# GATE plot (1600 x 800)
grp_bmi_p <- plotDLM(grpDLM, exp_y = sub_exp) +
  facet_wrap(~group, ncol = 7, labeller = labeller(group = bmi.label)) +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(legend.title = element_blank()) +
  theme(
    axis.title.y = element_text(margin = margin(t = 0, r = 0, b = 0, l = 10)) # Adjust 'r' (right) for more space
  )


grpDLM$plotData %>% filter(upper < 0)

pdf(
  paste0("PublicationFigures/", sub_exp, "/", sub_exp, "_main_bmi.pdf"),
  height = 3,
  width = 6
)
print(grp_bmi_p)
dev.off()


# --------------------------
# MotherBMI for PM2.5 all
sub_mod1 <- "MotherBMI"

# grouping
grpDLM <- estDLM(
  fit,
  fit$data[complete.cases(fit$data), ],
  exposure = sub_exp,
  createGrpIdx_all(fit, fit$data[complete.cases(fit$data), ], sub_mod1),
  verbose = F
)

# # plotting facet label
# bmi.label <- gsub("Mother", "", names(grpDLM$n))  # Label
# bmi.label <- c(bmi.label[1:(length(bmi.label)-1)], "37.8 \u2264 BMI")
# names(bmi.label) <- names(grpDLM$n) # Actual values
#
# bmi.label <- c("BMI < 23", "BMI in [23, 34)", "34 \u2264 BMI") # Label
# names(bmi.label) <- c(
#   "MotherBMI < 23",
#   "MotherBMI in [23, 34)",
#   "MotherBMI >= 34"
# ) # Actual values

# GATE plot (1600 x 800)
grp_bmi_p <- plotDLM(grpDLM, exp_y = sub_exp) +
  facet_wrap(~group) +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(legend.title = element_blank()) +
  theme(
    axis.title.y = element_text(margin = margin(t = 0, r = 0, b = 0, l = 10)) # Adjust 'r' (right) for more space
  )


grpDLM$plotData %>% filter(upper < 0)

pdf(
  paste0("PublicationFigures/", sub_exp, "/", sub_exp, "_main_bmi_all.pdf"),
  height = 8,
  width = 12
)
print(grp_bmi_p)
dev.off()


# --------------------------
# Education age for PM2.5
sub_mod1 <- "MEducOrd"


# grouping
grpDLM <- estDLM(
  fit,
  fit$data[complete.cases(fit$data), ],
  exposure = sub_exp,
  createGrpIdx_all(fit, fit$data[complete.cases(fit$data), ], sub_mod1),
  verbose = F
)


edu.label <- c(
  "< HS degree",
  "HS degree",
  "Assoc. degree",
  "College degree",
  "Advanced degree"
) # Label
names(edu.label) <- c(
  "MEducOrd < 1.5",
  "MEducOrd in [1.5, 2.5)",
  "MEducOrd in [2.5], 3.5)",
  "MEducOrd in [4.5, 4.5)",
  "MEducOrd >= 4.5"
) # Actual values
# grpDLM$plotData$group = factor(grpDLM$plotData$group, levels=c( "<15k", "15_24k", "25_34k", "35_49k", "50_74k", ">75k"))

# GATE plot (1600 x 800)
grp_edu_p <- plotDLM(grpDLM, exp_y = sub_exp) +
  facet_wrap(~group, ncol = 6, labeller = labeller(group = edu.label)) +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(legend.title = element_blank())

grp_edu_p


# ----------------------------------------------------------------------------------------
# Income x Maternal age
# ----------------------------------------------------------------------------------------
sub_mod1 <- "MatAge"
sub_mod2 <- "IncomeOrd"

grpIdx <- create2GrpIdx(
  fit,
  fit$data[complete.cases(fit$data), ],
  sub_mod1,
  sub_mod2
)
grpDLM <- estDLM(
  fit,
  fit$data[complete.cases(fit$data), ],
  exposure = sub_exp,
  grpIdx,
  verbose = F
)

# plotting facet label
age.label <- c("Age < 25", "25 \u2264 Age") # Label
names(age.label) <- c("MatAge < 25", "MatAge >= 25") # Actual values

income.label <- c("Income < 35k", "35k \u2264 Income") # Label
names(income.label) <- c("IncomeOrd < 3.5", "IncomeOrd >= 3.5") # Actual values

grp_age_by_income_p <- plotDLM(grpDLM, groups = 2, exp_y = sub_exp) +
  facet_grid(
    grp1 ~ grp2,
    labeller = labeller(grp1 = age.label, grp2 = income.label)
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(
    axis.title.y = element_text(margin = margin(t = 0, r = 0, b = 0, l = 10)) # Adjust 'r' (right) for more space
  )

grp_age_by_income_p

pdf(
  paste0(
    "PublicationFigures/",
    sub_exp,
    "/",
    sub_exp,
    "_main_age_by_income.pdf"
  ),
  height = 4,
  width = 4
)
print(grp_age_by_income_p)
dev.off()


# ----------------------------------------------------------------------------------------
# Income x Maternal age with BMI color
# ----------------------------------------------------------------------------------------
# (Cat x Num)
sub_mod1 <- "MatAge"
sub_mod2 <- "IncomeOrd"

sample_size <- 100

exp_y_label <- ifelse(
  sub_exp == sub_exp,
  expression("Difference in BWGAZ for\n1 SD difference in log PM"[2.5]),
  "Difference in BWGAZ for \n1SD difference in temperature"
)


# modifier 1
spl <- splitpoints(fit, var = sub_mod1, round = 2)
spl$cumu <- cumsum(spl$proportion)
mid_loc1 <- 25 #spl$location[length(which(spl$cumu < 0.5)) + 1]
mod1_num <- c(
  paste0(sub_mod1, " < ", mid_loc1),
  paste0(sub_mod1, " >= ", mid_loc1)
)


mod1_cat <- pull(unique(fit$data[, sub_mod1]))

# modifier 2
spl <- splitpoints(fit, var = sub_mod2, round = 2)
spl$cumu <- cumsum(spl$proportion)
mid_loc2 <- 3.5 #spl$location[length(which(spl$cumu < 0.5)) + 1]
mod2_num <- c(
  paste0(sub_mod2, " < ", mid_loc2),
  paste0(sub_mod2, " >= ", mid_loc2)
)

comb <- expand.grid(mod1_num, mod2_num) %>%
  mutate(comb = paste0(Var1, " & ", Var2))
names(comb) <- c(sub_mod1, sub_mod2, "comb")

# DLM calculation
list_num <- vector("list", length = nrow(comb))
dlm_list = vector("list", length = nrow(comb))
dlm_lower_list = vector("list", length = nrow(comb))
dlm_upper_list = vector("list", length = nrow(comb))

names(list_num) <- names(dlm_list) <- names(dlm_lower_list) <- names(
  dlm_upper_list
) <- comb$comb


names(list_num)[1]
list_num[[1]] <-
  fit$data[
    fit$data[, sub_mod1] < mid_loc1 & fit$data[, sub_mod2] < mid_loc2,
  ] %>%
  sample_n(sample_size) %>%
  mutate(Var1 = mod1_num[1], Var2 = mod2_num[1])
names(list_num)[2]
list_num[[2]] <-
  fit$data[
    fit$data[, sub_mod1] >= mid_loc1 & fit$data[, sub_mod2] < mid_loc2,
  ] %>%
  sample_n(sample_size) %>%
  mutate(Var1 = mod1_num[2], Var2 = mod2_num[1])
names(list_num)[3]
list_num[[3]] <-
  fit$data[
    fit$data[, sub_mod1] < mid_loc1 & fit$data[, sub_mod2] >= mid_loc2,
  ] %>%
  sample_n(sample_size) %>%
  mutate(Var1 = mod1_num[1], Var2 = mod2_num[2])
names(list_num)[4]
list_num[[4]] <-
  fit$data[
    fit$data[, sub_mod1] >= mid_loc1 & fit$data[, sub_mod2] >= mid_loc2,
  ] %>%
  sample_n(sample_size) %>%
  mutate(Var1 = mod1_num[2], Var2 = mod2_num[2])

names(list_num)[3]
list_num[[3]] %>% dplyr::select(MatAge, IncomeOrd, Var1, Var2)


# DLM for each subgroup
for (cluster in comb$comb) {
  mod = list_num[[cluster]]
  n = nrow(mod)

  # Build 'draws' list for each exposure
  draws <- lapply(1:fit$mcmcIter, function(i) matrix(0.0, n, fit$pExp))

  # Iterate
  for (i in 1:nrow(fit$TreeStructs)) {
    # Check if it is the selected exposure
    if (fit$TreeStructs$exp[i] != (which(fit$expNames == sub_exp) - 1)) {
      next
    }

    # Extract mcmc iteration count and the rule
    Iter <- fit$TreeStructs$Iter[i]
    Rule <- fit$TreeStructs$Rule[i]
    if (Rule == "") {
      idx <- 1:n
    } else {
      idx <- which(eval(parse(text = Rule)))
    }

    t <- fit$TreeStructs$tmin[i]:fit$TreeStructs$tmax[i]
    est <- fit$TreeStructs$est[i]
    draws[[Iter]][idx, t] <- draws[[Iter]][idx, t] + est
  }

  # posterior mcmc calculation
  draws <- array(do.call(c, draws), c(n, fit$pExp, fit$mcmcIter))

  # Exposure effect plot
  dlmest <- sapply(1:(fit$pExp), function(t) {
    rowMeans(draws[, t, , drop = F])
  }) # All of n / t = 1 / all mcmc
  dlmest.lower <- sapply(1:(fit$pExp), function(t) {
    apply(draws[, t, , drop = F], 1, quantile, probs = (1 - 0.95) / 2)
  })
  dlmest.upper <- sapply(1:(fit$pExp), function(t) {
    apply(draws[, t, , drop = F], 1, quantile, probs = 1 - (1 - 0.95) / 2)
  })

  dlm_list[[cluster]] <- dlmest
  dlm_lower_list[[cluster]] <- dlmest.lower
  dlm_upper_list[[cluster]] <- dlmest.upper
}


# Combine DLM to a longer data frame with the cluster assignment
dlm_df <- as.data.frame(do.call(rbind, dlm_list))
colnames(dlm_df) <- 1:fit$pExp
dlm_df <- cbind(dlm_df, as.data.frame(do.call(rbind, list_num))) # Combine modifier information for colors
dlm_df$Obs <- rep(1:sample_size, nrow(comb))
dlm_df <- dlm_df %>%
  pivot_longer(1:fit$pExp, names_to = "Week", values_to = "Effect") %>%
  mutate(Week = as.numeric(Week))

# Label
age.label <- c("Age < 25", "25 \u2264 Age") # Label
names(age.label) <- c("MatAge < 25", "MatAge >= 25") # Actual values

income.label <- c("Income < 35k", "35k \u2264 Income") # Label
names(income.label) <- c("IncomeOrd < 3.5", "IncomeOrd >= 3.5") # Actual values


# Match facet factor order
dlm_df$Var1 <- factor(dlm_df$Var1, levels = unique(dlm_df$Var1))

# Plot
dlm_df <- dlm_df %>%
  mutate(BMIcat = ifelse(MotherBMI < 23, 1, ifelse(MotherBMI < 34, 2, 3)))
dlm_df$BMIcat <- factor(
  dlm_df$BMIcat,
  levels = 1:3,
  labels = c("Low", "Medium", "High")
)

ind_age_income_p <- ggplot(
  dlm_df,
  aes(x = Week, y = Effect, col = BMIcat)
  # ifelse(MotherBMI<23,"Low",ifelse(MotherBMI<34,"Medium","High"))
  #MotherBMI) #ifelse(2 >= MEducOrd,"Low","High"))
) +
  geom_hline(yintercept = 0, linetype = "dashed", col = "black", alpha = 0.4) +
  geom_line(aes(group = Obs), alpha = 0.3) +
  theme_bw(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5)) +
  labs(x = "Gestational week", y = exp_y_label) +
  scale_x_continuous(expand = c(0, 0)) +
  facet_grid(
    Var1 ~ Var2,
    labeller = labeller(Var1 = age.label, Var2 = income.label)
  ) +
  theme(
    # legend.title = element_blank(),
    legend.position = "bottom",
    legend.key.width = unit(1, "cm"),
    axis.title.y = element_text(margin = margin(t = 0, r = 0, b = 0, l = 10)) # Adjust 'r' (right) for more space
  ) +
  guides(colour = guide_legend(override.aes = list(linewidth = 4))) +
  labs(color = "BMI")
#scale_color_gradient2(low = "blue", midpoint = 30, mid = "white", high = "red")
# ylim(c(-0.0008, 0.0006))

ind_age_income_p


grp_age_by_income_p + ind_age_income_p


pdf(
  paste0(
    "PublicationFigures/",
    sub_exp,
    "/",
    sub_exp,
    "_main_age_by_income_individual.pdf"
  ),
  height = 4,
  width = 4
)
print(ind_age_income_p)
dev.off()


# ------------------------------------------------------------------------
# Effect difference between young vs old in the lowest two income groups
# ------------------------------------------------------------------------
# The threshold is the age of 25
sub_mod1 <- "MatAge"
sub_mod2 <- "IncomeOrd"

# Marginalized effect of two groups
# 1. Poor & Young (PY)
# 2. Poor & Old (PO)

# *** use line 91 ***
grpDLM_pypo <- estDLM(
  fit,
  fit$data[complete.cases(fit$data), ],
  exposure = sub_exp,
  create2GrpIdx(fit, fit$data[complete.cases(fit$data), ], sub_mod1, sub_mod2),
  verbose = F,
  return.mcmc = T
) # extract mcmc

# Lazy subgroup GATE plot for sanity check
plotDLM(grpDLM_pypo, exp_y = sub_exp)

# Extract MCMC
p_yl_mcmc <- grpDLM_pypo$mcmc$`MatAge < 25 & IncomeOrd < 3.5`
p_ol_mcmc <- grpDLM_pypo$mcmc$`MatAge >= 25 & IncomeOrd < 3.5`
diff_mcmc <- p_yl_mcmc - p_ol_mcmc


CE_yl <- colSums(p_yl_mcmc)
CE_ol <- colSums(p_ol_mcmc)
CE_yl_ol <- colSums(diff_mcmc)

CE_by_income_age <- rbind(
  data.frame(
    group = "MatAge < 25 & IncomeOrd < 3.5",
    mean = mean(CE_yl),
    lower = quantile(CE_yl, 0.025),
    upper = quantile(CE_yl, 0.975)
  ),
  data.frame(
    group = "MatAge >= 25 & IncomeOrd < 3.5",
    mean = mean(CE_ol),
    lower = quantile(CE_ol, 0.025),
    upper = quantile(CE_ol, 0.975)
  ),
  data.frame(
    group = "difference in lower income",
    mean = mean(CE_yl_ol),
    lower = quantile(CE_yl_ol, 0.025),
    upper = quantile(CE_yl_ol, 0.975)
  )
)


# Data frame for plotting
diff_df <- data.frame(
  time = 1:fit$pExp,
  est = rowMeans(diff_mcmc),
  lower = apply(diff_mcmc, 1, quantile, probs = 0.025),
  upper = apply(diff_mcmc, 1, quantile, probs = 0.975)
)

# Plot the difference
p_low_income_age_difference <- ggplot(diff_df) +
  geom_hline(yintercept = 0, color = "red") +
  geom_ribbon(
    aes(x = as.numeric(time - 1), ymin = lower, ymax = upper),
    fill = "grey",
    alpha = 0.7
  ) +
  geom_line(aes(x = as.numeric(time - 1), y = est)) +
  theme_bw(base_size = 14) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(
    x = "Gestational week",
    y = expression("Between group difference in difference\nin BWGAZ for 1 SD change in log PM"[
      2.5
    ])
  ) +
  theme(
    axis.title.y = element_text(margin = margin(t = 0, r = 0, b = 0, l = 10)) # Adjust 'r' (right) for more space
  ) +
  ylim(-0.0035, 0.0015)
p_low_income_age_difference

pdf(
  paste0(
    "PublicationFigures/",
    sub_exp,
    "/",
    sub_exp,
    "_main_difference_by_age_lowincome.pdf"
  ),
  height = 4,
  width = 4
)
print(p_low_income_age_difference)
dev.off()


# Extract MCMC
p_yh_mcmc <- grpDLM_pypo$mcmc$`MatAge < 25 & IncomeOrd >= 3.5`
p_oh_mcmc <- grpDLM_pypo$mcmc$`MatAge >= 25 & IncomeOrd >= 3.5`
diff_mcmc <- p_yh_mcmc - p_oh_mcmc

CE_yh <- colSums(p_yh_mcmc)
CE_oh <- colSums(p_oh_mcmc)
CE_yh_oh <- colSums(diff_mcmc)

CE_by_income_age <- rbind(
  CE_by_income_age,
  rbind(
    data.frame(
      group = "MatAge < 25 & IncomeOrd >= 3.5",
      mean = mean(CE_yh),
      lower = quantile(CE_yh, 0.025),
      upper = quantile(CE_yh, 0.975)
    ),
    data.frame(
      group = "MatAge >= 25 & IncomeOrd >= 3.5",
      mean = mean(CE_oh),
      lower = quantile(CE_oh, 0.025),
      upper = quantile(CE_oh, 0.975)
    ),
    data.frame(
      group = "difference in higher income",
      mean = mean(CE_yh_oh),
      lower = quantile(CE_yh_oh, 0.025),
      upper = quantile(CE_yh_oh, 0.975)
    )
  )
)

# Data frame for plotting
diff_df <- data.frame(
  time = 1:fit$pExp,
  est = rowMeans(diff_mcmc),
  lower = apply(diff_mcmc, 1, quantile, probs = 0.025),
  upper = apply(diff_mcmc, 1, quantile, probs = 0.975)
)

# Plot the difference
p_high_income_age_difference <- ggplot(diff_df) +
  geom_hline(yintercept = 0, color = "red") +
  geom_ribbon(
    aes(x = as.numeric(time - 1), ymin = lower, ymax = upper),
    fill = "grey",
    alpha = 0.7
  ) +
  geom_line(aes(x = as.numeric(time - 1), y = est)) +
  theme_bw(base_size = 14) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(
    x = "Gestational week",
    y = expression("Between group difference in difference\nin BWGAZ for 1 SD change in log PM"[
      2.5
    ])
  ) +
  theme(
    axis.title.y = element_text(margin = margin(t = 0, r = 0, b = 0, l = 10)) # Adjust 'r' (right) for more space
  ) +
  ylim(-0.0035, 0.0015)
p_high_income_age_difference


pdf(
  paste0(
    "PublicationFigures/",
    sub_exp,
    "/",
    sub_exp,
    "_main_difference_by_age_highincome.pdf"
  ),
  height = 4,
  width = 4
)
print(p_high_income_age_difference)
dev.off()

write_csv(
  CE_by_income_age,
  file = paste0(
    "PublicationFigures/",
    sub_exp,
    "/",
    sub_exp,
    "_main_cumulative_effect_income_age.csv"
  )
)

# ------------------------------------------------------------------------
# IGNORE AFTER THIS
# ------------------------------------------------------------------------

# MatAge x MotherBMI for PM2.5
sub_mod1 <- "MatAge"
sub_mod2 <- "MotherBMI"


grpIdx <- create2GrpIdx(
  fit,
  fit$data[complete.cases(fit$data), ],
  sub_mod1,
  sub_mod2
)
grpDLM <- estDLM(
  fit,
  fit$data[complete.cases(fit$data), ],
  exposure = sub_exp,
  grpIdx,
  verbose = F
)

# plotting facet label
age.label <- c("Age < 25", "25 \u2264 Age") # Label
names(age.label) <- c("MatAge < 25", "MatAge >= 25") # Actual values

bmi.label <- c("BMI < 23", "BMI in [23, 34)", "34 \u2264 BMI") # Label
names(bmi.label) <- c(
  "MotherBMI < 23",
  "MotherBMI in [23, 34)",
  "MotherBMI >= 34"
) # Actual values

plotDLM(grpDLM, groups = 2, exp_y = sub_exp) +
  facet_grid(
    grp1 ~ grp2,
    labeller = labeller(grp1 = age.label, grp2 = bmi.label)
  ) +
  theme(plot.title = element_text(hjust = 0.5))


# Race x MatAge for temperature
# Maternal age for PM2.5: Inputs
sub_mod1 <- "MatAge"
sub_mod2 <- "IncomeOrd"


grpDLM <- estDLM(
  fit,
  fit$data[complete.cases(fit$data), ],
  exposure = sub_exp,
  create2GrpIdx(fit, fit$data[complete.cases(fit$data), ], sub_mod1, sub_mod2),
  verbose = F
)

# plotting facet label
age.label <- c("Age < 25", "25 \u2264 Age") # Label
names(age.label) <- c("MatAge < 25", "MatAge >= 25") # Actual values

income.label <- c("15_24k", "<15k", "25_34k", "35_49k", "50_74k", ">75k") # Label
names(income.label) <- c("15_24k", "<15k", "25_34k", "35_49k", "50_74k", ">75k") # Actual values


grp_age_income_p <- plotDLM(grpDLM, groups = 2, exp_y = sub_exp) +
  facet_grid(
    grp1 ~ grp2,
    labeller = labeller(grp1 = age.label, grp2 = income.label)
  ) +
  theme(plot.title = element_text(hjust = 0.5))


pdf(
  paste0(
    "PublicationFigures/",
    sub_exp,
    "/",
    sub_exp,
    "_draft_revision_plots.pdf"
  ),
  height = 5,
  width = 12
)

grp_age_p + ggtitle("1A")
grp_bmi_p + ggtitle("1B")
grp_income_p + ggtitle("1C")
grp_age_income_p + ggtitle("2A")
ind_age_income_p + ggtitle("2B")

dev.off()


# Main figures
# grp_age_p # 1600 x 800 pm_age
# grp_bmi_p # 1600 x 800 pm_bmi
# grp_hisp_race_p # 1200 x 800
# ind_hisp_race_p # 1200 x 800
# grp_age_race_p # 1200 x 800
# ind_age_race_p # 1200 x 800
#
#
# # Supplemental (also can just use shiny)
age_split # 1200 x 900
bmi_split
