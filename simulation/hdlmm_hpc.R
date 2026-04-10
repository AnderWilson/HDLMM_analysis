# Author: Seongwon Im
# 
# Description:
# This R script is used to summarize the simulation results from HPC.
# It performs the following main tasks for each scenario:
# 1. Local simulation set up & performance measure calculation (HDLMM, FS-HDLMM, TDLMM)
# 2. Import csv files of hpc simulation
# 3. Calculates and creates a performance table (main text)
# 4. Visualization of the performance measures with boxplots
# 5. Creates boxplots for shrinkage sensitivity analysis


# ----------------------------------------------------------------------------------------
# Setup 
# ----------------------------------------------------------------------------------------
set.seed(2412)

packages = c("tidyverse", "ggplot2", "dlmtree", "scales", "patchwork", 
             "data.table", "gridExtra", "grid", "ggpubr", "knitr", "kableExtra")
lapply(packages, library, character.only = TRUE)

# Operator
`%notin%` <- Negate(`%in%`)




# ----------------------------------------------------------------------------------------
# Simulation 1 (Local) prior to HPC 
# ----------------------------------------------------------------------------------------
# Simulated data & Fitting
scn = "D"
D <- sim.dlmtree(sim = scn, n = 1000)
fit <- dlmtree(y ~ ., data = D$dat, 
               exposure.data = D$exposure.dat, 
               mixture.interactions = "noself", 
               dlm.type = "hdlmm", 
               step.prob.tdlm = c(0.3, 0.3, 0.3),
               n.burn = 2000, 
               n.iter = 5000, 
               n.thin = 5,
               n.trees = 20,
               diagnostics = T)

# DLM cpp index process
DLM <- fit$TreeStructs %>% mutate(exp = exp + 1)


# -------------------------------------
# Modifier tree size
# -------------------------------------
tree_df <- as.data.frame(fit$treeDLMAccept)
colnames(tree_df) <- c("iter", "tree", "type", "step", "success", "exp", "size", "stepMhr", "ratio")
tree_df %>% 
  mutate(type = ifelse(type == 0, "mod", 
                       ifelse(type == 1, "dlm1", "dlm2"))) %>% 
  filter(iter != 0) %>% 
  filter(type == "mod") %>% 
  ggplot(aes(x = iter, y = size)) + 
  geom_line(col = "aquamarine3", linewidth = 0.2) + 
  facet_wrap(~tree) +
  theme_bw() + 
  labs(x = "Iteration", y = "Terminal node #", title = "PM2.5: Tree size traceplot")


# -----------------------------------
# RMSE & Coverage
# -----------------------------------
# Generate estimated DLM for each observation
mod = D$dat %>% select(-y)
n = nrow(mod) 
exposure = 1:length(D$exposure.dat)

# Build 'draws' list for each exposure
draws <- lapply(1:fit$mcmcIter, function(i) matrix(0.0, n, fit$pExp))
draws_list <- list(e1 = draws,
                   e2 = draws,
                   e3 = draws)

# Iterate through DLM matrix and add to draws
print(paste0("Total number of DLM rows are ", nrow(DLM)))

for(exp in exposure){
  for(i in 1:nrow(DLM)){
    if(i %% 10^5 == 0){
      print(i)
    }
    
    # Check if it is the selected exposure
    if(DLM$exp[i] != exp){
      next
    }
    
    # Extract mcmc iteration count and the rule
    Iter <- DLM$Iter[i]
    Rule <- DLM$Rule[i]
    if (Rule == ""){
      idx <- 1:n
    } else {
      idx <- which(eval(parse(text = Rule)))
    }
    
    t <- DLM$tmin[i]:DLM$tmax[i]
    est <- DLM$est[i]
    draws_list[[exp]][[Iter]][idx, t] <- draws_list[[exp]][[Iter]][idx, t] + est
  }
}
  
# posterior mcmc calculation
dlmest_list <- list(e1 = list(dlmest = NA, 
                              dlmest.lower = NA, 
                              dlmest.upper = NA),
                    e2 = list(dlmest = NA, 
                              dlmest.lower = NA, 
                              dlmest.upper = NA),
                    e3 = list(dlmest = NA, 
                              dlmest.lower = NA, 
                              dlmest.upper = NA))

for(exp in exposure){
  draws <- array(do.call(c, draws_list[[exp]]), c(n, fit$pExp, fit$mcmcIter))
  
  # Exposure effect plot
  dlmest_list[[exp]][[1]] <- sapply(1:(fit$pExp), function(t) {rowMeans(draws[, t, , drop=F])}) # All of n / t = 1 / all mcmc // Mean
  dlmest_list[[exp]][[2]] <- sapply(1:(fit$pExp), function(t) {apply(draws[, t, , drop=F], 1, quantile, probs = (1 - 0.95)/2)})  # Lower
  dlmest_list[[exp]][[3]] <- sapply(1:(fit$pExp), function(t) {apply(draws[, t, , drop=F], 1, quantile, probs = 1 - (1 - 0.95)/2)}) # Upper
}


# Compute true DLM from the generated data
true_dlm_list = list(e1 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e1)),
                     e2 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e2)),
                     e3 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e3)))
for(exp in exposure){
  exp_idx = D$fixedIdx[[exp]]
  for(idx in exp_idx){
    true_dlm_list[[exp]][idx, ] = D$dlmFun(D$dat[idx, , drop = F])/D$sd.f
  }
}

# Compute RMSE per exposure
rmse = rep(NA, length(exposure))
for(exp in exposure){
  error_mtx <- true_dlm_list[[exp]] - dlmest_list[[exp]][[1]]
  row_rmse <- sqrt(rowMeans(error_mtx^2))
  rmse[exp] <- mean(row_rmse)
}
rmse


# Compute CrI & Coverage per exposure
coverage = rep(NA, length(exposure))
for(exp in exposure){
  covered_mtx <- (dlmest_list[[exp]][[2]] < true_dlm_list[[exp]]) & (true_dlm_list[[exp]] < dlmest_list[[exp]][[3]])
  row_ci <- rowMeans(covered_mtx)
  coverage[exp] <- mean(row_ci)
}
coverage


# TP / FP / Precision per exposure
row_tp = rep(NA, n)
row_fp = rep(NA, n)
row_precision = rep(NA, n)

for(row in 1:n){
  # e1
  cw_e1 <- sum(true_dlm_list[[1]][row, ] > 0)   # Critical window
  ncw_e1 <- sum(true_dlm_list[[1]][row, ] == 0) # Non-critical window
  cc_e1 <- sum((dlmest_list[[1]][[2]][row, ] > 0) & (true_dlm_list[[1]][row, ] > 0)) # correctly classified
  fc_e1 <- sum(((dlmest_list[[1]][[2]][row, ] > 0) | (dlmest_list[[1]][[3]][row, ] < 0)) & (true_dlm_list[[1]][row, ] == 0))
  
  # e2
  cw_e2 <- sum(true_dlm_list[[2]][row, ] > 0)   # Critical window
  ncw_e2 <- sum(true_dlm_list[[2]][row, ] == 0) # Non-critical window
  cc_e2 <- sum((dlmest_list[[2]][[2]][row, ] > 0) & (true_dlm_list[[2]][row, ] > 0)) # correctly classified
  fc_e2 <- sum(((dlmest_list[[2]][[2]][row, ] > 0) | (dlmest_list[[2]][[3]][row, ] < 0)) & (true_dlm_list[[2]][row, ] == 0))
  
  # e3
  cw_e3 <- sum(true_dlm_list[[3]][row, ] > 0)   # Critical window
  ncw_e3 <- sum(true_dlm_list[[3]][row, ] == 0) # Non-critical window
  cc_e3 <- sum((dlmest_list[[3]][[2]][row, ] > 0) & (true_dlm_list[[3]][row, ] > 0)) # correctly classified
  fc_e3 <- sum(((dlmest_list[[3]][[2]][row, ] > 0) | (dlmest_list[[3]][[3]][row, ] < 0)) & (true_dlm_list[[3]][row, ] == 0))
  
  # tp / fp
  row_tp[row] <- (cc_e1 + cc_e2 + cc_e3) / (cw_e1 + cw_e2 + cw_e3)
  row_fp[row] <- (fc_e1 + fc_e2 + fc_e3) / (ncw_e1 + ncw_e2 + ncw_e3)
}

(tp = mean(row_tp))
(fp = mean(row_fp))
(precision = tp / (tp + fp))


# posterior inclusion probability
c(pip(fit))



# ----------------------------------------------------------------------------------------
# DLM plot per subgroup
# ----------------------------------------------------------------------------------------
for(exp in exposure){
  # DLM / interaction fitting for each groups
  mod_df = data.frame("mod_num" = c(3, 3, -3, -3), 
                      "mod_bin" = c(1, 0, 0, 1), 
                      "mod_scale" = c(1, 1, 1, 1))
  
  mod = cbind(mod_df, D$dat[1:4, 4:13])
  n = nrow(mod)
  
  # Build 'draws' list for exposure
  draws <- lapply(1:fit$mcmcIter, function(i) matrix(0.0, n, fit$pExp))
  
  # Iterate through DLM matrix and add to draws
  for(i in 1:nrow(DLM)){
    # Check if it is the selected exposure
    if(DLM$exp[i] != exp){
      next
    }
    
    # Extract mcmc iteration count and the rule
    Iter <- DLM$Iter[i]
    Rule <- DLM$Rule[i]
    if (Rule == ""){
      idx <- 1:n
    } else {
      idx <- which(eval(parse(text = Rule)))
    }
    
    t <- DLM$tmin[i]:DLM$tmax[i]
    est <- DLM$est[i]
    draws[[Iter]][idx, t] <- draws[[Iter]][idx, t] + est
  }
  
  # posterior mcmc calculation
  draws <- array(do.call(c, draws), c(n, fit$pExp, fit$mcmcIter))
  
  # Exposure effect plot
  dlmest <- sapply(1:(fit$pExp), function(t) {rowMeans(draws[, t, , drop=F])}) # All of n / t = 1 / all mcmc
  dlmest.lower <- sapply(1:(fit$pExp), function(t) {apply(draws[, t, , drop=F], 1, quantile, probs = (1 - 0.95)/2)})
  dlmest.upper <- sapply(1:(fit$pExp), function(t) {apply(draws[, t, , drop=F], 1, quantile, probs = 1 - (1 - 0.95)/2)})
  
  # Prepare a data.frame for plotting
  Lags = 1:37
  dlmest_df = cbind.data.frame(mod_df, dlmest)
  dlmest.lwr_df = cbind.data.frame(mod_df, dlmest.lower)
  dlmest.upr_df = cbind.data.frame(mod_df, dlmest.upper)
  
  dlmest_df_wide <- dlmest_df %>% 
    pivot_longer(cols = -c("mod_num", "mod_bin", "mod_scale"),
                 names_to = "Lags",
                 values_to = "Effect")
  dlmest.lwr_df_wide <- dlmest.lwr_df %>% 
    pivot_longer(cols = -c("mod_num", "mod_bin", "mod_scale"),
                 names_to = "Lags",
                 values_to = "Effect")
  dlmest.upr_df_wide <- dlmest.upr_df %>% 
    pivot_longer(cols = -c("mod_num", "mod_bin", "mod_scale"),
                 names_to = "Lags",
                 values_to = "Effect")
  
  # Combine three data frames
  dlmest_df_wide$lwr = dlmest.lwr_df_wide$Effect
  dlmest_df_wide$upr = dlmest.upr_df_wide$Effect
  dlmest_df_wide$Lags <- as.integer(dlmest_df_wide$Lags)
  dlmest_df_wide$mod_num <- as.factor(dlmest_df_wide$mod_num)
  dlmest_df_wide$mod_bin <- as.factor(dlmest_df_wide$mod_bin)
  
  # Plot
  p <- ggplot(dlmest_df_wide, aes(x = Lags, y = Effect)) +
        geom_line() +
        geom_ribbon(aes(ymin = lwr, ymax = upr),
                    linetype = "dotted", color = "red", alpha = 0.1, fill = "gray") +
        theme_bw(base_size = 16) + 
        labs(title = paste0("Main effects of Exposure ", exp), 
             x = "Time", y = "Exposure effect") + 
        facet_grid(mod_bin ~ mod_num, labeller = label_both)
  
  assign(paste0("e", exp), p)
}

e1
e2
e3


# MIX interaction plot only for noself / all
MIX = fit$MIX
MIX_list = list()

which_interaction = 1

for(mod_idx in 1:nrow(mod_df)){
  mod = mod_df[mod_idx, ]
  n = nrow(mod)
  
  for (i in sort(unique(MIX$exp1))) {
    for (j in sort(unique(MIX$exp2))) {
      draws <- lapply(1:fit$mcmcIter, function(i) matrix(0, fit$pExp, fit$pExp))
      
      if(i == j){
        next
      }
      
      # Subsetting matrix with exposure combination
      newMIX = MIX[which(MIX$exp1 == i & MIX$exp2 == j), ]
      
      # First Subset with rules
      for(row in 1:nrow(newMIX)){
        Iter <- newMIX$Iter[row]
        Rule <- newMIX$Rule[row]
        if (Rule == ""){
          idx <- 1:n
        } else {
          idx <- which(eval(parse(text = Rule)))
          if(length(idx) == 0){ # avoid integer(0) problem
            idx = 0
          }
        }
        
        if(idx == 1){
          t1range <- newMIX$tmin1[row]:newMIX$tmax1[row]
          t2range <- newMIX$tmin2[row]:newMIX$tmax2[row]
          est <- newMIX$est[row]
          
          for(t1 in t1range){
            for(t2 in t2range){
              draws[[Iter]][t1, t2] <- draws[[Iter]][t1, t2] + est
            }
          }
        }
      }
      
      mixname <- paste0(fit$expNames[i + 1], "-", fit$expNames[j + 1])
      MIX_list[[mixname]] <- draws
    }
  }
  
  MIX_list_sum <- list()
  for(ee in 1:length(MIX_list)){
    MIX_ee = MIX_list[[ee]]
    
    # Average of matrices
    mixEst <- Reduce("+", MIX_ee)/length(MIX_ee)
    
    MIX_list_sum[[names(MIX_list)[ee]]] <- mixEst
  }
  
  plotDat <- data.frame(x = rep(1:fit$pExp, fit$pExp),
                        y = rep(1:fit$pExp, each = fit$pExp))
  
  plotDat <- cbind.data.frame(plotDat,
                              Effect = c(MIX_list_sum[[which_interaction]]))
  
  xName = substring(names(MIX_list_sum)[which_interaction], 1, 2)
  yName = substring(names(MIX_list_sum)[which_interaction], 4, 5)
  
  p <- ggplot(plotDat, aes(x = `x`, y = `y`, z = `Effect`, fill = `Effect`)) +
    geom_tile() +
    scale_fill_viridis_c() +
    labs(x = xName, y = yName, title = paste0("num: ", mod$mod_num, 
                                              ", bin: ", mod$mod_bin))
  
  assign(paste0("mix", mod_idx), p)
}

interaction_plot <- ggarrange(mix1, mix2, mix3, mix4, ncol = 2, nrow = 2)
ggarrange(e1, e2, e3, interaction_plot, ncol = 2, nrow = 2)




# ----------------------------------------------------------------------------------------
# Competing method: TDLMMall: Simulation 1 (Local)
# ----------------------------------------------------------------------------------------
D <- sim.dlmtree(sim = "D", n = 5000)
fit <- tdlmm(y ~ ., 
             data = D$dat, 
             exposure.data = D$exposure.dat, 
             mixture.interactions = "noself",
             family = "gaussian",
             n.trees = 20, n.burn = 2500, n.iter = 10000, n.thin = 10)

# Exposures
colMeans(fit$expCount)

# Summary
fit_sum <- summary(fit, conf.level = 0.95)

# Compute true DLM
n = nrow(D$dat)
exposure = 1:length(D$exposure.dat)
true_dlm_list = list(e1 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e1)),
                     e2 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e2)),
                     e3 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e3)))
for(exp in exposure){
  exp_idx = D$fixedIdx[[exp]]
  for(idx in exp_idx){
    true_dlm_list[[exp]][idx, ] = D$dlmFun(D$dat[idx, , drop = F])/D$sd.f
  }
}

# Compute RMSE
rmse = rep(NA, length(exposure))
for(exp in exposure){
  error_mtx <- sweep(true_dlm_list[[exp]], 2, fit_sum$DLM[[exp]]$marg.matfit)
  row_rmse <- sqrt(rowMeans(error_mtx^2))
  rmse[exp] <- mean(row_rmse)
}
rmse*100

# Compute CrI & Coverage
coverage = rep(NA, length(exposure))
for(exp in exposure){
  covered_mtx <- (fit_sum$DLM[[exp]]$marg.cilower < true_dlm_list[[exp]]) & (true_dlm_list[[exp]] < fit_sum$DLM[[exp]]$marg.ciupper)
  row_ci <- rowMeans(covered_mtx)
  coverage[exp] <- mean(row_ci)
}
coverage


# TP / FP / Precision
row_tp = rep(NA, n)
row_fp = rep(NA, n)

for(row in 1:n){
  # e1
  cw_e1 <- sum(true_dlm_list[[1]][row, ] > 0)   # Critical window
  ncw_e1 <- sum(true_dlm_list[[1]][row, ] == 0) # Non-critical window
  cc_e1 <- sum((fit_sum$DLM[[1]]$marg.cilower > 0) & (true_dlm_list[[1]][row, ] > 0)) # correctly classified
  fc_e1 <- sum(((fit_sum$DLM[[1]]$marg.cilower > 0) | (fit_sum$DLM[[1]]$marg.ciupper < 0)) & (true_dlm_list[[1]][row, ] == 0))
  
  # e2
  cw_e2 <- sum(true_dlm_list[[2]][row, ] > 0)   # Critical window
  ncw_e2 <- sum(true_dlm_list[[2]][row, ] == 0) # Non-critical window
  cc_e2 <- sum((fit_sum$DLM[[2]]$marg.cilower > 0) & (true_dlm_list[[2]][row, ] > 0)) # correctly classified
  fc_e2 <- sum(((fit_sum$DLM[[2]]$marg.cilower > 0) | (fit_sum$DLM[[2]]$marg.ciupper < 0)) & (true_dlm_list[[2]][row, ] == 0))
  
  # e3
  cw_e3 <- sum(true_dlm_list[[3]][row, ] > 0)   # Critical window
  ncw_e3 <- sum(true_dlm_list[[3]][row, ] == 0) # Non-critical window
  cc_e3 <- sum((fit_sum$DLM[[3]]$marg.cilower > 0) & (true_dlm_list[[3]][row, ] > 0)) # correctly classified
  fc_e3 <- sum(((fit_sum$DLM[[3]]$marg.cilower > 0) | (fit_sum$DLM[[3]]$marg.ciupper < 0)) & (true_dlm_list[[3]][row, ] == 0))
  
  # tp / fp
  row_tp[row] <- (cc_e1 + cc_e2 + cc_e3) / (cw_e1 + cw_e2 + cw_e3)
  row_fp[row] <- (fc_e1 + fc_e2 + fc_e3) / (ncw_e1 + ncw_e2 + ncw_e3)
}

(tp = mean(row_tp))
(fp = mean(row_fp))
(precision = tp / (tp + fp))






# ----------------------------------------------------------------------------------------
# Competing method: TDLMMsub: Simulation 1 (Local)
# ----------------------------------------------------------------------------------------
D <- sim.dlmtree(sim = "D", n = 5000)
fit1 <- tdlmm(y ~ ., 
             data = D$dat[D$fixedIdx[[1]], ], 
             exposure.data = list("e1" = D$exposure.dat$e1[D$fixedIdx[[1]], ],
                                  "e2" = D$exposure.dat$e2[D$fixedIdx[[1]], ],
                                  "e3" = D$exposure.dat$e3[D$fixedIdx[[1]], ]), 
             mixture.interactions = "noself",
             family = "gaussian",
             n.trees = 30, n.burn = 2500, n.iter = 5000, n.thin = 2)

fit2 <- tdlmm(y ~ ., 
              data = D$dat[D$fixedIdx[[2]], ], 
              exposure.data = list("e1" = D$exposure.dat$e1[D$fixedIdx[[2]], ],
                                   "e2" = D$exposure.dat$e2[D$fixedIdx[[2]], ],
                                   "e3" = D$exposure.dat$e3[D$fixedIdx[[2]], ]), 
              mixture.interactions = "noself",
              family = "gaussian",
              n.trees = 30, n.burn = 2500, n.iter = 5000, n.thin = 2)
fit3 <- tdlmm(y ~ ., 
              data = D$dat[D$fixedIdx[[3]], ], 
              exposure.data = list("e1" = D$exposure.dat$e1[D$fixedIdx[[3]], ],
                                   "e2" = D$exposure.dat$e2[D$fixedIdx[[3]], ],
                                   "e3" = D$exposure.dat$e3[D$fixedIdx[[3]], ]), 
              mixture.interactions = "noself",
              family = "gaussian",
              n.trees = 30, n.burn = 2500, n.iter = 5000, n.thin = 2)

# Exposures
colMeans(fit1$expCount)
colMeans(fit2$expCount)
colMeans(fit3$expCount)

# Summary
fit1_sum <- summary(fit1, conf.level = 0.95)
fit2_sum <- summary(fit2, conf.level = 0.95)
fit3_sum <- summary(fit3, conf.level = 0.95)
fit_sum_list <- list(fit1_sum, fit2_sum, fit3_sum)




# Compute true DLM
n = nrow(D$dat)
exposure = 1:length(D$exposure.dat)
group = 1:length(D$exposure.dat)

# Obtain true dlm for each exposure
true_dlm_list = list(e1 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e1)),
                     e2 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e2)),
                     e3 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e3)))
for(exp in exposure){
  exp_idx = D$fixedIdx[[exp]]
  for(idx in exp_idx){
    true_dlm_list[[exp]][idx, ] <- D$dlmFun(D$dat[idx, , drop = F])/D$sd.f
  }
}

# Compute RMSE
rmse = rep(NA, length(exposure))
for(exp in exposure){
  error_mtx <- matrix(nrow = 0, ncol = ncol(D$exposure.dat$e1))
  for(g in group){
    idx <- D$fixedIdx[[g]]
    error_mtx <- rbind(error_mtx, sweep(true_dlm_list[[exp]][idx, ], 2, fit_sum_list[[g]]$DLM[[exp]]$marg.matfit))
  }
  row_rmse <- sqrt(rowMeans(error_mtx^2))
  rmse[exp] <- mean(row_rmse)
}
rmse*100

# Compute CrI & Coverage
coverage = rep(NA, length(exposure))
for(exp in exposure){
  covered_mtx <- matrix(nrow = n, ncol = ncol(D$exposure.dat$e1))
  for(g in group){
    idx <- D$fixedIdx[[g]]
    for(i in idx){
      covered_mtx[i, ] <- (fit_sum_list[[g]]$DLM[[exp]]$marg.cilower < true_dlm_list[[exp]][i, ]) & 
                             (true_dlm_list[[exp]][i, ] < fit_sum_list[[g]]$DLM[[exp]]$marg.ciupper)
    }
  }
  row_ci <- rowMeans(covered_mtx)
  coverage[exp] <- mean(row_ci)
}
coverage



# TP / FP / Precision
row_tp = rep(NA, n)
row_fp = rep(NA, n)

for(g in group){
  for(row in D$fixedIdx[[g]]){
    # e1
    cw_e1 <- sum(true_dlm_list[[1]][row, ] > 0)   # Critical window
    ncw_e1 <- sum(true_dlm_list[[1]][row, ] == 0) # Non-critical window
    cc_e1 <- sum((fit_sum_list[[g]]$DLM[[1]]$marg.cilower > 0) & (true_dlm_list[[1]][row, ] > 0)) # correctly classified
    fc_e1 <- sum(((fit_sum_list[[g]]$DLM[[1]]$marg.cilower > 0) | (fit_sum_list[[g]]$DLM[[1]]$marg.ciupper < 0)) & (true_dlm_list[[1]][row, ] == 0))
    
    # e2
    cw_e2 <- sum(true_dlm_list[[2]][row, ] > 0)   # Critical window
    ncw_e2 <- sum(true_dlm_list[[2]][row, ] == 0) # Non-critical window
    cc_e2 <- sum((fit_sum_list[[g]]$DLM[[2]]$marg.cilower > 0) & (true_dlm_list[[2]][row, ] > 0)) # correctly classified
    fc_e2 <- sum(((fit_sum_list[[g]]$DLM[[2]]$marg.cilower > 0) | (fit_sum_list[[g]]$DLM[[2]]$marg.ciupper < 0)) & (true_dlm_list[[2]][row, ] == 0))
    
    # e3
    cw_e3 <- sum(true_dlm_list[[3]][row, ] > 0)   # Critical window
    ncw_e3 <- sum(true_dlm_list[[3]][row, ] == 0) # Non-critical window
    cc_e3 <- sum((fit_sum_list[[g]]$DLM[[3]]$marg.cilower > 0) & (true_dlm_list[[3]][row, ] > 0)) # correctly classified
    fc_e3 <- sum(((fit_sum_list[[g]]$DLM[[3]]$marg.cilower > 0) | (fit_sum_list[[g]]$DLM[[3]]$marg.ciupper < 0)) & (true_dlm_list[[3]][row, ] == 0))
    
    # tp / fp
    row_tp[row] <- (cc_e1 + cc_e2 + cc_e3) / (cw_e1 + cw_e2 + cw_e3)
    row_fp[row] <- (fc_e1 + fc_e2 + fc_e3) / (ncw_e1 + ncw_e2 + ncw_e3)
  }
}

(tp = mean(row_tp))
(fp = mean(row_fp))
(precision = tp / (tp + fp))





# ----------------------------------------------------------------------------------------
# Scenario 1 HPC simulation
# ----------------------------------------------------------------------------------------
# HDLMM: HPC Scenario 1 result 
setwd("Scn1/")

# Our method
HDLMMns <- read.csv("scn1_ns.csv", header = FALSE)
HDLMMns <- HDLMMns %>% mutate(V3 = "HDLMM")

# HDLMMadd
HDLMMadd <- read.csv("scn1_add.csv", header = FALSE)
HDLMMadd <- HDLMMadd %>% mutate(V3 = "HDLMMadd")

# Checking the tree numbers (HDLMM specific)
HDLMM_scn1_df <- bind_rows(HDLMMns, HDLMMadd) 
colnames(HDLMM_scn1_df) <- c("Simnum", "Scn", "Method", 
                             "RMSE_e1", "RMSE_e2", "RMSE_e3",
                             "Coverage_e1", "Coverage_e2", "Coverage_e3",
                             "Treenum_e1", "Treenum_e2", "Treenum_e3",
                             "TP", "FP", "Precision")

# Removing exposure count for dlm trees as we don't use them
HDLMMns <- HDLMMns[, -(10:12)]
HDLMMadd <- HDLMMadd[, -(10:12)]

# Competing methods
TDLMMall <- read.csv("scn1_Tall.csv", header = FALSE) %>% mutate(V3 = "TDLMM")
TDLMMsub <- read.csv("scn1_sub.csv", header = FALSE) %>% mutate(V3 = "FS-TDLMM")

TDLMM_df <- bind_rows(TDLMMall, TDLMMsub) 
colnames(TDLMM_df) <- c("Simnum", "Scn", "Method", 
                       "RMSE_e1", "RMSE_e2", "RMSE_e3",
                       "Coverage_e1", "Coverage_e2", "Coverage_e3",
                       "TP", "FP", "Precision")


# Combine 4 models
scn1_df <- bind_rows(HDLMM_scn1_df, TDLMM_df)


# Summary numbers
scn1_summmary <- scn1_df %>% group_by(Method) %>% 
  summarise(RMSE_e1 = round(mean(RMSE_e1)*100, 3),
            RMSE_e2 = round(mean(RMSE_e2)*100, 3),
            RMSE_e3 = round(mean(RMSE_e3)*100, 3),
            Coverage_e1 = round(mean(Coverage_e1), 3),
            Coverage_e2 = round(mean(Coverage_e2), 3),
            Coverage_e3 = round(mean(Coverage_e3), 3),
            TP = round(mean(TP), 3),
            FP = round(mean(FP), 3),
            Precision = round(mean(Precision), 3))

kable(scn1_summmary, format = "html", caption = "HDLMM Scenario 1") %>%
  kable_styling("striped", full_width = FALSE) %>%
  kable_styling(font_size = 24)




# Boxplots (1400x700)
# RMSE --------------------------------------------------
scn1_df %>%
  select(Simnum, Method, paste0("RMSE_e", 1:3)) %>%
  pivot_longer(-c(Simnum, Method), names_to = "Component") %>% 
  mutate(Component = paste0(str_sub(Component, -1))) %>% 
  ggplot(aes(x = Method, y = value, col = Component)) + 
  geom_boxplot(
    size = 1.2,  # Adjust the line thickness
    outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
    outlier.size = 3  # Adjust the size of the outliers
  ) + 
  theme_bw(base_size = 24) + 
  labs(y = "RMSE (x100)")

# RMSE combined
scn1_df %>%
  select(Simnum, Method, paste0("RMSE_e", 1:3)) %>%
  mutate(RMSE = (RMSE_e1 + RMSE_e2 + RMSE_e3)/3) %>% 
  ggplot(aes(x = Method, y = RMSE)) + 
  geom_boxplot(
    size = 1.2,  # Adjust the line thickness
    outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
    outlier.size = 3  # Adjust the size of the outliers
  ) + 
  theme_bw(base_size = 24) + 
  labs(y = "RMSE (x100)", title = "RMSE")

# Coverage -------------------------------------------------
scn1_df %>%
  select(Simnum, Method, paste0("Coverage_e", 1:3)) %>%
  pivot_longer(-c(Simnum, Method), names_to = "Component") %>% 
  mutate(Component = paste0(str_sub(Component, -1))) %>% 
  ggplot(aes(x = Method, y = value, col = Component)) + 
  geom_boxplot(
    size = 1.2,  # Adjust the line thickness
    outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
    outlier.size = 3  # Adjust the size of the outliers
  ) + 
  theme_bw(base_size = 24) + 
  labs(y = "Coverage rate")

# Coverage combined (800x900)
scn1_df %>%
  select(Simnum, Method, paste0("Coverage_e", 1:3)) %>%
  mutate(Cov = (Coverage_e1 + Coverage_e2 + Coverage_e3)/3) %>% 
  ggplot(aes(x = Method, y = Cov)) + 
  geom_boxplot(
    size = 1.2,  # Adjust the line thickness
    outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
    outlier.size = 3  # Adjust the size of the outliers
  ) + 
  theme_bw(base_size = 24) + 
  labs(y = "Coverage rate", title = "Coverage")

# TP / FP / Precision -------------------------------------------------
scn1_df %>%
  select(Simnum, Method, TP, FP, Precision) %>%
  pivot_longer(-c(Simnum, Method), names_to = "Measure") %>%
  mutate(Measure = factor(Measure, levels = c("TP", "FP", "Precision"))) %>% 
  ggplot(aes(x = Method, y = value, col = Measure)) + 
    geom_boxplot(
      size = 1.2,  # Adjust the line thickness
      outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
      outlier.size = 3  # Adjust the size of the outliers
    ) + 
    theme_bw(base_size = 24) + 
    labs(y = "Rate")

# Only Precision -------------------------------------------------
scn1_df %>%
  select(Simnum, Method, Precision) %>%
  ggplot(aes(x = Method, y = Precision)) + 
    geom_boxplot(
      size = 1.2,  # Adjust the line thickness
      outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
      outlier.size = 3  # Adjust the size of the outliers
    ) + 
    theme_bw(base_size = 24) + 
    labs(y = "Rate", title = "Precision")


# PIP for HDLMMns (1600 x 800) -------------------------------------------------
scn1_pip <- read.csv("PIP/scn1_add_pip.csv", header = FALSE)
scn1_pip %>% 
  rename("mod_num" = "V1",
         "mod_bin" = "V2",
         "mod_scale" = "V3",
         "c1" = "V4",
         "c2" = "V5",
         "c3" = "V6",
         "c4" = "V7",
         "c5" = "V8",
         "b1" = "V9",
         "b2" = "V10",
         "b3" = "V11",
         "b4" = "V12",
         "b5" = "V13") %>%
  pivot_longer(everything(), names_to = "Modifier", values_to = "PIP") %>% 
  ggplot(aes(x = Modifier, y = PIP)) + 
  geom_boxplot(
    size = 1.2,  # Adjust the line thickness
    outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
    outlier.size = 3  # Adjust the size of the outliers
  ) + 
  theme_bw(base_size = 24) #+ 
  #labs(title = "Scn 1: Modifiers posterior inclusion probability")





# ----------------------------------------------------------------------------------------
# Scenario 1 Shrinkage sensitivity analysis
# ----------------------------------------------------------------------------------------
# Create an empty list to store the data frames
data_list <- list()

# Get a list of CSV files in the folder
csv_files <- list.files(path = "Shrinkage", 
                        pattern = ".csv", full.names = TRUE)

# Read each CSV file and append to the data list
data_list <- lapply(csv_files, function(file) {
  read.csv(file, header = FALSE) 
})

# Combine all the data frames in the list into one
shrinkage_df <- do.call(rbind, data_list)
colnames(shrinkage_df) <- c("Simnum", "Scn", "Method", "Shrinkage",
                            "RMSE_e1", "RMSE_e2", "RMSE_e3",
                            "Coverage_e1", "Coverage_e2", "Coverage_e3",
                            "TP", "FP", "Precision")

# Plots
# RMSE (1000 x 800)
shrinkage_df %>%
  select(Simnum, Method, Shrinkage, paste0("RMSE_e", 1:3)) %>%
  pivot_longer(-c(Simnum, Method, Shrinkage), names_to = "Component") %>% 
  mutate(Component = paste0("Q", str_sub(Component, -1))) %>% 
  ggplot(aes(x = Shrinkage, y = value, fill = Component)) + 
  geom_boxplot(
    size = 1.2,  # Adjust the line thickness
    outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
    outlier.size = 3  # Adjust the size of the outliers
  ) + 
  facet_wrap(~Method) +
  theme_bw(base_size = 24) + 
  labs(y = "RMSE", title = "HDLMM: Scenario 1 (Shrinkage sensitivity)", subtitle = "RMSE per component (x100)")

# Coverage (1400x800)
shrinkage_df %>%
  select(Simnum, Method, Shrinkage, paste0("Coverage_e", 1:3)) %>%
  pivot_longer(-c(Simnum, Method, Shrinkage), names_to = "Component") %>% 
  mutate(Component = paste0("Q", str_sub(Component, -1))) %>% 
  ggplot(aes(x = Shrinkage, y = value, fill = Component)) + 
  geom_boxplot(
    size = 1.2,  # Adjust the line thickness
    outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
    outlier.size = 3  # Adjust the size of the outliers
  ) + 
  facet_wrap(~Method) +
  theme_bw(base_size = 24) + 
  labs(y = "RMSE", title = "HDLMM: Scenario 1 (Shrinkage sensitivity)", subtitle = "Coverage per component")

# Precision (1400x800)
shrinkage_df %>%
  select(Simnum, Method, Shrinkage, TP, FP, Precision) %>%
  pivot_longer(-c(Simnum, Method, Shrinkage), names_to = "Measure") %>%
  mutate(Measure = factor(Measure, levels = c("TP", "FP", "Precision"))) %>% 
  ggplot(aes(x = Shrinkage, y = value, col = Measure)) + 
  geom_boxplot(
    size = 1.2,  # Adjust the line thickness
    outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
    outlier.size = 3  # Adjust the size of the outliers
  ) + 
  facet_wrap(~Method) +
  theme_bw(base_size = 24) + 
  labs(y = "Rate", title = "HDLMM: Scenario 1 (Shrinkage sensitivity)", subtitle = "Combined TP, FP, Precision")




# ----------------------------------------------------------------------------------------
# Scenario 1 MSPE
# ----------------------------------------------------------------------------------------
# Create an empty list to store the data frames
data_list <- list()

# Get a list of CSV files in the folder
csv_files <- list.files(path = "MSPE", 
                        pattern = ".csv", full.names = TRUE)

# Read each CSV file and append to the data list
data_list <- lapply(csv_files, function(file) {
  read.csv(file, header = FALSE) 
})

# Combine all the data frames in the list into one
mspe_df <- do.call(rbind, data_list)
colnames(mspe_df) <- c("Simnum", "Scn", 
                       "HDLMMadd", "HDLMMadd_ex",
                       "HDLMMns", "HDLMMns_ex",
                       "TDLMMns", "TDLMMns_ex")

mspe_df %>% select(HDLMMadd, HDLMMns, TDLMMns, HDLMMadd_ex, HDLMMns_ex, TDLMMns_ex) %>% colMeans()















# ----------------------------------------------------------------------------------------
# Simulation 2 (Local)
# ----------------------------------------------------------------------------------------
D <- sim.dlmtree(sim = "E", n = 5000)
fit <- dlmtree(y ~ ., 
               data = D$dat, 
               exposure.data = D$exposure.dat, 
               mixture.interactions = "noself", 
               shrinkage = "all", # all , exposures, trees
               dlm.type = "hdlmm", 
               n.burn = 2000, 
               n.iter = 5000, 
               n.thin = 10,
               n.trees = 20,
               diagnostics = F)

# DLM & MIX process
DLM <- fit$TreeStructs %>% mutate(exp = exp + 1)

# RMSE & Coverage
mod = D$dat %>% select(-y)
n = nrow(mod) 
exposure = 1:length(D$exposure.dat)

# Build 'draws' list for each exposure
draws <- lapply(1:fit$mcmcIter, function(i) matrix(0.0, n, fit$pExp))
draws_list <- list(e1 = draws, e2 = draws)

# Iterate through DLM matrix and add to draws
print(paste0("Total number of DLM rows are ", nrow(DLM)))

for(exp in exposure){
  for(i in 1:nrow(DLM)){
    if(i %% 100000 == 0){
      print(i)
    }
    
    # Check if it is the selected exposure
    if(DLM$exp[i] != exp){
      next
    }
    
    # Extract mcmc iteration count and the rule
    Iter <- DLM$Iter[i]
    Rule <- DLM$Rule[i]
    if (Rule == ""){
      idx <- 1:n
    } else {
      idx <- which(eval(parse(text = Rule)))
    }
    
    t <- DLM$tmin[i]:DLM$tmax[i]
    est <- DLM$est[i]
    draws_list[[exp]][[Iter]][idx, t] <- draws_list[[exp]][[Iter]][idx, t] + est
  }
}

# posterior mcmc calculation
dlmest_list <- list(e1 = list(dlmest = NA, 
                              dlmest.lower = NA, 
                              dlmest.upper = NA),
                    e2 = list(dlmest = NA, 
                              dlmest.lower = NA, 
                              dlmest.upper = NA))

for(exp in exposure){
  draws <- array(do.call(c, draws_list[[exp]]), c(n, fit$pExp, fit$mcmcIter))
  
  # Exposure effect plot
  dlmest_list[[exp]][[1]] <- sapply(1:(fit$pExp), function(t) {rowMeans(draws[, t, , drop=F])}) # All of n / t = 1 / all mcmc // Mean
  dlmest_list[[exp]][[2]] <- sapply(1:(fit$pExp), function(t) {apply(draws[, t, , drop=F], 1, quantile, probs = (1 - 0.95)/2)})  # Lower
  dlmest_list[[exp]][[3]] <- sapply(1:(fit$pExp), function(t) {apply(draws[, t, , drop=F], 1, quantile, probs = 1 - (1 - 0.95)/2)}) # Upper
}


# Compute true DLM
true_dlm_list = list(e1 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e1)),
                     e2 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e2)))

for(exp in exposure){
  if(exp == 1){
    for(g in 1:2){ # Two groups of main effect from e1 (margDLM1)
      g_idx = D$fixedIdx[[g]]
      if(g == 1){
        for(idx in g_idx){ # Need to add marginalization from e2 but the mean is 0 
          true_dlm_list[[exp]][idx, ] = (D$dat$mod_scale[idx]) * D$dlmFun(D$dat[idx, , drop = F])$e1 / D$sd.f
        }
      } else {
        for(idx in g_idx){
          true_dlm_list[[exp]][idx, ] = (D$dat$mod_scale[idx]) * D$dlmFun(D$dat[idx, , drop = F]) / D$sd.f
        }
      }
    }
  } else {
    true_dlm_list[[exp]][idx, ] = 0 # No main effect from e2 (margDLM2)
  }
}

# Compute RMSE
rmse = rep(NA, length(exposure))
for(exp in exposure){
  error_mtx <- true_dlm_list[[exp]] - dlmest_list[[exp]][[1]]
  row_rmse <- sqrt(rowMeans(error_mtx^2))
  rmse[exp] <- mean(row_rmse)
}
rmse*100

# Compute CrI
coverage = rep(NA, length(exposure))
for(exp in exposure){
  covered_mtx <- (dlmest_list[[exp]][[2]] < true_dlm_list[[exp]]) & (true_dlm_list[[exp]] < dlmest_list[[exp]][[3]])
  row_ci <- rowMeans(covered_mtx)
  coverage[exp] <- mean(row_ci)
}
coverage


# TP / FP / Precision -> Need to combine the exposures as FP may have 0 denominator
row_tp = rep(NA, n)
row_fp = rep(NA, n)
row_precision = rep(NA, n)

for(row in 1:n){
  # e1
  cw_e1 <- sum(true_dlm_list[[1]][row, ] > 0)   # Critical window
  ncw_e1 <- sum(true_dlm_list[[1]][row, ] == 0) # Non-critical window
  cc_e1 <- sum((dlmest_list[[1]][[2]][row, ] > 0) & (true_dlm_list[[1]][row, ] > 0)) # correctly classified
  fc_e1 <- sum(((dlmest_list[[1]][[2]][row, ] > 0) | (dlmest_list[[1]][[3]][row, ] < 0)) & (true_dlm_list[[1]][row, ] == 0))
  
  # e2
  cw_e2 <- sum(true_dlm_list[[2]][row, ] > 0)   # Critical window
  ncw_e2 <- sum(true_dlm_list[[2]][row, ] == 0) # Non-critical window
  cc_e2 <- sum((dlmest_list[[2]][[2]][row, ] > 0) & (true_dlm_list[[2]][row, ] > 0)) # correctly classified
  fc_e2 <- sum(((dlmest_list[[2]][[2]][row, ] > 0) | (dlmest_list[[2]][[3]][row, ] < 0)) & (true_dlm_list[[2]][row, ] == 0))
  
  # tp / fp
  row_tp[row] <- (cc_e1 + cc_e2) / (cw_e1 + cw_e2)
  row_fp[row] <- (fc_e1 + fc_e2) / (ncw_e1 + ncw_e2)
}

(tp = mean(row_tp))
(fp = mean(row_fp))
(precision = tp / (tp + fp))

# posterior inclusion probability
c(pip(fit))





# ----------------------------------------------------------------------------------------
# Competing method: TDLMMall: Simulation 2 (Local)
# ----------------------------------------------------------------------------------------
D <- sim.dlmtree(sim = "E", n = 5000)
fit <- tdlmm(y ~ ., 
             data = D$dat, 
             exposure.data = D$exposure.dat, 
             mixture.interactions = "noself",
             family = "gaussian",
             n.trees = 30, n.burn = 2500, n.iter = 5000, n.thin = 2)


# Summary
fit_sum <- summary(fit, conf.level = 0.95)

# RMSE & Coverage
mod = D$dat %>% select(-y)
n = nrow(D$dat)
exposure = 1:length(D$exposure.dat)
true_dlm_list = list(e1 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e1)),
                     e2 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e2)))

for(exp in exposure){
  if(exp == 1){
    for(g in 1:2){ # Two groups of main effect from e1 (margDLM1)
      g_idx = D$fixedIdx[[g]]
      if(g == 1){
        for(idx in g_idx){ # Need to add marginalization from e2 but the mean is 0 
          true_dlm_list[[exp]][idx, ] = (D$dat$mod_scale[idx]) * D$dlmFun(D$dat[idx, , drop = F])$e1 / D$sd.f
        }
      } else {
        for(idx in g_idx){
          true_dlm_list[[exp]][idx, ] = (D$dat$mod_scale[idx]) * D$dlmFun(D$dat[idx, , drop = F]) / D$sd.f
        }
      }
    }
    # } else {
    #   true_dlm_list[[exp]] = 0 # No main effect from e2 (margDLM2)
    # }
  }
}

# Compute RMSE
rmse = rep(NA, length(exposure))
for(exp in exposure){
  error_mtx <- sweep(true_dlm_list[[exp]], 2, fit_sum$DLM[[exp]]$marg.matfit)
  row_rmse <- sqrt(rowMeans(error_mtx^2))
  rmse[exp] <- mean(row_rmse)
}
rmse*100

# Compute CrI & Coverage
coverage = rep(NA, length(exposure))
for(exp in exposure){
  covered_mtx <- (fit_sum$DLM[[exp]]$marg.cilower < true_dlm_list[[exp]]) & (true_dlm_list[[exp]] < fit_sum$DLM[[exp]]$marg.ciupper)
  row_ci <- rowMeans(covered_mtx)
  coverage[exp] <- mean(row_ci)
}
coverage


# TP / FP / Precision -> Need to combine the exposures as fp may have 0 denominator
row_tp = rep(NA, n)
row_fp = rep(NA, n)

for(row in 1:n){
  # e1
  cw_e1 <- sum(true_dlm_list[[1]][row, ] > 0)   # Critical window
  ncw_e1 <- sum(true_dlm_list[[1]][row, ] == 0) # Non-critical window
  cc_e1 <- sum((fit_sum$DLM[[1]]$marg.cilower > 0) & (true_dlm_list[[1]][row, ] > 0)) # correctly classified
  fc_e1 <- sum(((fit_sum$DLM[[1]]$marg.cilower > 0) | (fit_sum$DLM[[1]]$marg.ciupper < 0)) & (true_dlm_list[[1]][row, ] == 0))
  
  # e2
  cw_e2 <- sum(true_dlm_list[[2]][row, ] > 0)   # Critical window
  ncw_e2 <- sum(true_dlm_list[[2]][row, ] == 0) # Non-critical window
  cc_e2 <- sum((fit_sum$DLM[[2]]$marg.cilower > 0) & (true_dlm_list[[2]][row, ] > 0)) # correctly classified
  fc_e2 <- sum(((fit_sum$DLM[[2]]$marg.cilower > 0) | (fit_sum$DLM[[2]]$marg.ciupper < 0)) & (true_dlm_list[[2]][row, ] == 0))
  
  # tp / fp
  row_tp[row] <- (cc_e1 + cc_e2) / (cw_e1 + cw_e2)
  row_fp[row] <- (fc_e1 + fc_e2) / (ncw_e1 + ncw_e2)
}

(tp = mean(row_tp))
(fp = mean(row_fp))
(precision = tp / (tp + fp))





# ----------------------------------------------------------------------------------------
# Competing method: TDLMMsub: Simulation 2 (Local)
# ----------------------------------------------------------------------------------------
D <- sim.dlmtree(sim = "E", n = 5000)
fit1 <- tdlmm(y ~ ., 
              data = D$dat[D$fixedIdx[[1]], ], 
              exposure.data = list("e1" = D$exposure.dat$e1[D$fixedIdx[[1]], ],
                                   "e2" = D$exposure.dat$e2[D$fixedIdx[[1]], ]), 
              mixture.interactions = "noself",
              family = "gaussian",
              n.trees = 30, n.burn = 2500, n.iter = 5000, n.thin = 2)

fit2 <- tdlmm(y ~ ., 
              data = D$dat[D$fixedIdx[[2]], ], 
              exposure.data = list("e1" = D$exposure.dat$e1[D$fixedIdx[[2]], ],
                                   "e2" = D$exposure.dat$e2[D$fixedIdx[[2]], ]), 
              mixture.interactions = "none",
              family = "gaussian",
              n.trees = 30, n.burn = 2500, n.iter = 5000, n.thin = 2)

# Exposures
colMeans(fit1$expCount)
colMeans(fit2$expCount)

# Summary
fit1_sum <- summary(fit1, conf.level = 0.95)
fit2_sum <- summary(fit2, conf.level = 0.95)
fit_sum_list <- list(fit1_sum, fit2_sum)



# Compute true DLM
n = nrow(D$dat)
exposure = 1:length(D$exposure.dat)
group = 1:length(D$exposure.dat)

# Obtain true dlm for each exposure
true_dlm_list = list(e1 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e1)),
                     e2 = matrix(0, nrow = n, ncol = ncol(D$exposure.dat$e2)))
for(exp in exposure){
  if(exp == 1){
    for(g in 1:2){ # Two groups of main effect from e1 (margDLM1)
      g_idx = D$fixedIdx[[g]]
      if(g == 1){
        for(idx in g_idx){ # Need to add marginalization from e2 but the mean is 0 
          true_dlm_list[[exp]][idx, ] = (D$dat$mod_scale[idx]) * D$dlmFun(D$dat[idx, , drop = F])$e1 / D$sd.f
        }
      } else {
        for(idx in g_idx){
          true_dlm_list[[exp]][idx, ] = (D$dat$mod_scale[idx]) * D$dlmFun(D$dat[idx, , drop = F]) / D$sd.f
        }
      }
    }
  }
}

# Compute RMSE
rmse = rep(NA, length(exposure))
for(exp in exposure){
  error_mtx <- matrix(nrow = 0, ncol = ncol(D$exposure.dat$e1))
  for(g in group){
    idx <- D$fixedIdx[[g]]
    error_mtx <- rbind(error_mtx, sweep(true_dlm_list[[exp]][idx, ], 2, fit_sum_list[[g]]$DLM[[exp]]$marg.matfit))
  }
  row_rmse <- sqrt(rowMeans(error_mtx^2))
  rmse[exp] <- mean(row_rmse)
}
rmse*100

# Compute CrI & Coverage
coverage = rep(NA, length(exposure))
for(exp in exposure){
  covered_mtx <- matrix(nrow = n, ncol = ncol(D$exposure.dat$e1))
  for(g in group){
    idx <- D$fixedIdx[[g]]
    for(i in idx){
      covered_mtx[i, ] <- (fit_sum_list[[g]]$DLM[[exp]]$marg.cilower < true_dlm_list[[exp]][i, ]) & 
        (true_dlm_list[[exp]][i, ] < fit_sum_list[[g]]$DLM[[exp]]$marg.ciupper)
    }
  }
  row_ci <- rowMeans(covered_mtx)
  coverage[exp] <- mean(row_ci)
}
coverage



# TP / FP / Precision
row_tp = rep(NA, n)
row_fp = rep(NA, n)

for(g in group){
  for(row in D$fixedIdx[[g]]){
    # e1
    cw_e1 <- sum(true_dlm_list[[1]][row, ] > 0)   # Critical window
    ncw_e1 <- sum(true_dlm_list[[1]][row, ] == 0) # Non-critical window
    cc_e1 <- sum((fit_sum_list[[g]]$DLM[[1]]$marg.cilower > 0) & (true_dlm_list[[1]][row, ] > 0)) # correctly classified
    fc_e1 <- sum(((fit_sum_list[[g]]$DLM[[1]]$marg.cilower > 0) | (fit_sum_list[[g]]$DLM[[1]]$marg.ciupper < 0)) & (true_dlm_list[[1]][row, ] == 0))
    
    # e2
    cw_e2 <- sum(true_dlm_list[[2]][row, ] > 0)   # Critical window
    ncw_e2 <- sum(true_dlm_list[[2]][row, ] == 0) # Non-critical window
    cc_e2 <- sum((fit_sum_list[[g]]$DLM[[2]]$marg.cilower > 0) & (true_dlm_list[[2]][row, ] > 0)) # correctly classified
    fc_e2 <- sum(((fit_sum_list[[g]]$DLM[[2]]$marg.cilower > 0) | (fit_sum_list[[g]]$DLM[[2]]$marg.ciupper < 0)) & (true_dlm_list[[2]][row, ] == 0))
    
    # tp / fp
    row_tp[row] <- (cc_e1 + cc_e2) / (cw_e1 + cw_e2)
    row_fp[row] <- (fc_e1 + fc_e2) / (ncw_e1 + ncw_e2)
  }
}

(tp = mean(row_tp))
(fp = mean(row_fp))
(precision = tp / (tp + fp))





# ----------------------------------------------------------------------------------------
# Scenario 2 HPC simulation
# ----------------------------------------------------------------------------------------
setwd("../Scn2/")

# Our method
HDLMMns <- read.csv("Scn2_ns.csv", header = FALSE)
HDLMMns <- HDLMMns %>% mutate(V3 = "HDLMM")

# HDLMMadd
HDLMMadd <- read.csv("scn2_add.csv", header = FALSE)
HDLMMadd <- HDLMMadd %>% mutate(V3 = "HDLMMadd")

# Checking the tree numbers (HDLMM specific)
HDLMM_scn2_df <- bind_rows(HDLMMns, HDLMMadd) 
colnames(HDLMM_scn2_df) <- c("Simnum", "Scn", "Method", 
                             "RMSE_e1", "RMSE_e2", 
                             "Coverage_e1", "Coverage_e2", 
                             "Treenum_e1", "Treenum_e2", 
                             "TP", "FP", "Precision")

# Comment to check for tree num if desired
HDLMMns <- HDLMMns[, -(10:11)]
HDLMMadd <- HDLMMadd[, -(10:11)]

# Competing methods
TDLMMall <- read.csv("scn2_Tall.csv", header = FALSE) %>% mutate(V3 = "TDLMM")
TDLMMsub <- read.csv("scn2_sub.csv", header = FALSE) %>% mutate(V3 = "FS-TDLMM")

scn2_df <- bind_rows(TDLMMall, TDLMMsub) 
colnames(scn2_df) <- c("Simnum", "Scn", "Method", 
                       "RMSE_e1", "RMSE_e2", 
                       "Coverage_e1", "Coverage_e2", 
                       "TP", "FP", "Precision")

# Combine 4 models
scn2_df <- bind_rows(scn2_df, HDLMM_scn2_df)


# Summary numbers
scn2_summmary <- scn2_df %>% group_by(Method) %>% 
  summarise(RMSE_e1 = round(mean(RMSE_e1)*100, 4),
            RMSE_e2 = round(mean(RMSE_e2)*100, 4),
            Coverage_e1 = round(mean(Coverage_e1), 3),
            Coverage_e2 = round(mean(Coverage_e2), 3),
            TP = round(mean(TP), 3),
            FP = round(mean(FP), 3),
            Precision = round(mean(Precision), 3))

kable(scn2_summmary, format = "html", caption = "HDLMM Scenario 2") %>%
  kable_styling("striped", full_width = FALSE) %>%
  kable_styling(font_size = 24)



# Boxplots (1000 x 800)
# RMSE -------------------------------------
scn2_df %>%
  select(Simnum, Method, paste0("RMSE_e", 1:2)) %>%
  pivot_longer(-c(Simnum, Method), names_to = "Component") %>% 
  mutate(Component = paste0(str_sub(Component, -1))) %>% 
  ggplot(aes(x = Method, y = value, col = Component)) + 
  geom_boxplot(
    size = 1.2,  # Adjust the line thickness
    outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
    outlier.size = 3  # Adjust the size of the outliers
  ) + 
  theme_bw(base_size = 24) + 
  labs(y = "RMSE (x100)")
#, title = "HDLMM Scenario 2", subtitle = "RMSE per component ")

# RMSE combined
scn2_df %>%
  select(Simnum, Method, paste0("RMSE_e", 1:2)) %>%
  mutate(RMSE = (RMSE_e1 + RMSE_e2)/2) %>% 
  ggplot(aes(x = Method, y = RMSE)) + 
  geom_boxplot(
    size = 1.2,  # Adjust the line thickness
    outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
    outlier.size = 3  # Adjust the size of the outliers
  ) + 
  theme_bw(base_size = 24) + 
  labs(y = "RMSE (x100)", title = "RMSE")


# Coverage -------------------------------------
scn2_df %>%
  select(Simnum, Method, paste0("Coverage_e", 1:2)) %>%
  pivot_longer(-c(Simnum, Method), names_to = "Component") %>% 
  mutate(Component = paste0(str_sub(Component, -1))) %>% 
  ggplot(aes(x = Method, y = value, col = Component)) + 
  geom_boxplot(
    size = 1.2,  # Adjust the line thickness
    outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
    outlier.size = 3  # Adjust the size of the outliers
  ) + 
  theme_bw(base_size = 24) + 
  labs(y = "Coverage rate")
#, title = "HDLMM Scenario 2", subtitle = "Coverage per component")

# Coverage combined (800x900)
scn2_df %>%
  select(Simnum, Method, paste0("Coverage_e", 1:2)) %>%
  mutate(Cov = (Coverage_e1 + Coverage_e2)/2) %>% 
  ggplot(aes(x = Method, y = Cov)) + 
  geom_boxplot(
    size = 1.2,  # Adjust the line thickness
    outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
    outlier.size = 3  # Adjust the size of the outliers
  ) + 
  theme_bw(base_size = 24) + 
  labs(y = "Coverage rate", title = "Coverage")


# TP / FP / Precision -------------------------------------
scn2_df %>%
  select(Simnum, Method, TP, FP, Precision) %>%
  pivot_longer(-c(Simnum, Method), names_to = "Measure") %>%
  mutate(Measure = factor(Measure, levels = c("TP", "FP", "Precision"))) %>% 
  ggplot(aes(x = Method, y = value, col = Measure)) + 
  geom_boxplot(
    size = 1.2,  # Adjust the line thickness
    outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
    outlier.size = 3  # Adjust the size of the outliers
  ) + 
  theme_bw(base_size = 24) + 
  labs(y = "Rate")
#, title = "HDLMM Scenario 2", subtitle = "Combined TP, FP, Precision")

# Only Precision
scn2_df %>%
  select(Simnum, Method, Precision) %>%
  ggplot(aes(x = Method, y = Precision)) + 
  geom_boxplot(
    size = 1.2,  # Adjust the line thickness
    outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
    outlier.size = 3  # Adjust the size of the outliers
  ) + 
  theme_bw(base_size = 24) + 
  labs(y = "Rate", title = "Precision")



# PIP for HDLMMns (1600 x 800) -------------------------------------
scn2_pip <- read.csv("PIP/scn2_add_pip.csv", header = FALSE)
scn2_pip %>% 
  rename("mod_num" = "V1",
         "mod_bin" = "V2",
         "mod_scale" = "V3",
         "c1" = "V4",
         "c2" = "V5",
         "c3" = "V6",
         "c4" = "V7",
         "c5" = "V8",
         "b1" = "V9",
         "b2" = "V10",
         "b3" = "V11",
         "b4" = "V12",
         "b5" = "V13") %>%
  pivot_longer(everything(), names_to = "Modifier", values_to = "PIP") %>% 
  ggplot(aes(x = Modifier, y = PIP)) + 
  geom_boxplot(
    size = 1.2,  # Adjust the line thickness
    outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
    outlier.size = 3  # Adjust the size of the outliers
  ) + 
  theme_bw(base_size = 24) #+ 
  #labs(title = "Scn 2: Modifiers posterior inclusion probability")






# ----------------------------------------------------------------------------------------
# Scenario 2 MSPE
# ----------------------------------------------------------------------------------------
# Create an empty list to store the data frames
data_list <- list()

# Get a list of CSV files in the folder
csv_files <- list.files(path = "MSPE/", 
                        pattern = ".csv", full.names = TRUE)

# Read each CSV file and append to the data list
data_list <- lapply(csv_files, function(file) {
  read.csv(file, header = FALSE) 
})

# Combine all the data frames in the list into one
mspe_df <- do.call(rbind, data_list)
colnames(mspe_df) <- c("Simnum", "Scn", 
                       "HDLMMadd", "HDLMMadd_ex",
                       "HDLMMns", "HDLMMns_ex",
                       "TDLMMns", "TDLMMns_ex")

mspe_df %>% select(HDLMMadd, HDLMMns, TDLMMns, TDLMMns_ex, HDLMMadd_ex, HDLMMns_ex) %>% colMeans()





# ----------------------------------------------------------------------------------------
# Scenario 2 Shrinkage comparison
# ----------------------------------------------------------------------------------------
# Create an empty list to store the data frames
data_list <- list()

# Get a list of CSV files in the folder
csv_files <- list.files(path = "Shrinkage/", 
                        pattern = ".csv", full.names = TRUE)

# Read each CSV file and append to the data list
data_list <- lapply(csv_files, function(file) {
  read.csv(file, header = FALSE) 
})

# Combine all the data frames in the list into one
shrinkage_df <- do.call(rbind, data_list)
colnames(shrinkage_df) <- c("Simnum", "Scn", "Method", "Shrinkage",
                            "RMSE_e1", "RMSE_e2", 
                            "Coverage_e1", "Coverage_e2", 
                            "TP", "FP", "Precision")


# Summary numbers
shrinkage_df %>% group_by(Shrinkage) %>% 
  summarise(RMSE_e1 = mean(RMSE_e1)*100,
            RMSE_e2 = mean(RMSE_e2)*100,
            Coverage_e1 = mean(Coverage_e1),
            Coverage_e2 = mean(Coverage_e2),
            TP = mean(TP),
            FP = mean(FP),
            Precision = mean(Precision))


# Plots
# RMSE (1400 x 800)
shrinkage_df %>%
  select(Simnum, Method, Shrinkage, paste0("RMSE_e", 1:2)) %>%
  pivot_longer(-c(Simnum, Method, Shrinkage), names_to = "Component") %>% 
  mutate(Component = paste0("Q", str_sub(Component, -1))) %>% 
  ggplot(aes(x = Shrinkage, y = value, fill = Component)) + 
    geom_boxplot(
      size = 1.2,  # Adjust the line thickness
      outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
      outlier.size = 3  # Adjust the size of the outliers
    ) + 
    facet_wrap(~Method) +
    theme_bw(base_size = 24) + 
    labs(y = "RMSE", title = "HDLMM: Scenario 2 (Shrinkage sensitivity)", subtitle = "RMSE per component (x100)")

# Coverage (1400x800)
shrinkage_df %>%
  select(Simnum, Method, Shrinkage, paste0("Coverage_e", 1:2)) %>%
  pivot_longer(-c(Simnum, Method, Shrinkage), names_to = "Component") %>% 
  mutate(Component = paste0("Q", str_sub(Component, -1))) %>% 
  ggplot(aes(x = Shrinkage, y = value, fill = Component)) + 
    geom_boxplot(
      size = 1.2,  # Adjust the line thickness
      outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
      outlier.size = 3  # Adjust the size of the outliers
    ) + 
    facet_wrap(~Method) +
    theme_bw(base_size = 24) + 
    labs(y = "RMSE", title = "HDLMM: Scenario 2 (Shrinkage sensitivity)", subtitle = "Coverage per component")

# Precision (1400x800)
shrinkage_df %>%
  select(Simnum, Method, Shrinkage, TP, FP, Precision) %>%
  pivot_longer(-c(Simnum, Shrinkage), names_to = "Measure") %>%
  mutate(Measure = factor(Measure, levels = c("TP", "FP", "Precision"))) %>% 
  ggplot(aes(x = Shrinkage, y = value, col = Measure)) + 
    geom_boxplot(
      size = 1.2,  # Adjust the line thickness
      outlier.shape = 19,  # Adjust the shape of the outliers (e.g., solid circle)
      outlier.size = 3  # Adjust the size of the outliers
    ) + 
    facet_wrap(~Method) +
    theme_bw(base_size = 24) + 
    labs(y = "Rate", title = "HDLMM: Scenario 2 (Shrinkage sensitivity)", subtitle = "Combined TP, FP, Precision")





